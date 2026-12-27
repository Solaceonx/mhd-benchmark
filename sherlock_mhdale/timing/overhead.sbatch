#!/bin/bash -l
#SBATCH --job-name=ale-overhead
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --time=01:45:00
#SBATCH --mem=24G
#SBATCH --array=0-1%1
#SBATCH --output=timing-%A-%a.log
set -eo pipefail
module load python/3.12.1 gcc/12.4.0 openmpi/4.1.6
unset SLURM_TRES_PER_TASK ABEL_ONLY_INITIAL ABEL_SAVE ABEL_STOP_AFTER ABEL_RESTORE ABEL_IC_ORDER ABEL_ELEM_CELLS
export ABEL_N=$((64*(1+SLURM_ARRAY_TASK_ID))) ABEL_SUB=8 ABEL_BOX=periodic ABEL_VISC=1 ABEL_IC=l2 OMP_NUM_THREADS=1
export ABEL_SPEC="$SCRATCH/mhd-results-mhdale-l2full/rotor-mhdale-ale_l2-run-N${ABEL_N}-s42/data/ic.spec"
src="$SCRATCH/mhd-study/sherlock_mhdale"
source "$src/options.sh"
export MHDALE_ORDERS MHDALE_PERIODIC_ALE
mkdir "$SLURM_SUBMIT_DIR/N$ABEL_N"
cd "$SLURM_SUBMIT_DIR/N$ABEL_N"
python3 "$src/make_mesh.py" "$((ABEL_N/2))" mesh.mesh
python3 "$SLURM_SUBMIT_DIR/overhead.py" "$ABEL_N" "$SCRATCH/mhd-codes-sweep/mhdale-yipihey/build-abel-l2/MHD"
