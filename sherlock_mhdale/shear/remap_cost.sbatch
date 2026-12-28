#!/bin/bash -l
#SBATCH --job-name=ale-rcfl
#SBATCH --partition=kipac,normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=rcfl-%j.log
set -eo pipefail
here="$SLURM_SUBMIT_DIR"
cd "$here"
sha256sum -c inputs.sha256
export SWEEP_BUNDLE="$SCRATCH/mhd-instability/sherlock_sweep"
export MHD_CODES="$SCRATCH/mhd-codes-sweep" OMP_NUM_THREADS=1 ABEL_SUB=8
export MHD_RESULTS="$here"
exe="$SCRATCH/mhd-codes-instability/mhdale-build/MHD"
echo "1f70f055507b186d5cf0fa9c647e885fc32a6f17bde8c52ca61d140fc3f539c1  $exe" | sha256sum -c -
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_codes
prepare_environment
load_modules "gcc/12.4.0 openmpi/4.1.6"
unset SLURM_TRES_PER_TASK ABEL_RESTORE ABEL_SAVE ABEL_STOP_AFTER ABEL_FINAL_STATE ABEL_POINT_VALUES ABEL_IC_ORDER ABEL_ELEM_CELLS ABEL_VISC
n=${1:-64}
case "$n" in
  64) trials=(0 1 2 3 4 5) ;;
  128) trials=(0 1 2 3) ;;
  *) exit 2 ;;
esac
for i in "${trials[@]}";do
  python3 "$here/remap_cost.py" prepare "$SCRATCH/mhd-instability/sherlock_mhdale" "$i" "$n"
  echo "BEGIN $i"
  python3 "$here/$i/mhdale_run.py" mhdale ale_l2 configs/kh_uniform.toml "$n" "$here/$i/data" \
    --exe "$exe" --mpi "srun -n 8" --geometry plane --seed 42 --repeats 1 --device "$(hostname)" --device-kind cpu
  python3 "$here/remap_cost.py" "$i" "$n"
done
