#!/bin/bash -l
#SBATCH --job-name=ale-frontier
#SBATCH --partition=kipac,normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=score-%j.log
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
module load python/3.12.1 py-numpy/2.2.6_py312
export OPENBLAS_NUM_THREADS=1
python3 ale_factorial.py report
