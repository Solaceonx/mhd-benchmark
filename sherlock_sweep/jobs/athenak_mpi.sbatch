#!/bin/bash -l
# Build the pinned production source with MPI and the common-state initializer.
#SBATCH --job-name=athenak-mpi-build
#SBATCH --partition=normal,owners
#SBATCH --requeue
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load devel gcc/12.4.0 cuda/12.4.0 openmpi/4.1.6 cmake
base="${MHD_CODES:-$SCRATCH/mhd-codes-sweep}/athenak"
work="${L_SCRATCH_JOB:?}"
test "$(cd "$base" && git rev-parse HEAD)" = c5a0d7f9155a70149931bf0be5a4ffb673f2532a
rsync -a --exclude .git --exclude '/build*' "$base/" "$work/source/"
cp codes/athenak/abel_suite.cpp "$work/source/src/pgen/"
for overlay in forcing_work decay_events; do
    file="codes/athenak/$overlay.patch"
    if [[ -f "$file" ]]; then patch -d "$work/source" -p1 < "$file"; fi
done
cmake -S "$work/source" -B "$work/build" -D CMAKE_BUILD_TYPE=Release -D PROBLEM=abel_suite \
    -D Athena_ENABLE_MPI=ON -D Athena_SINGLE_PRECISION=OFF \
    -D Kokkos_ENABLE_CUDA=ON -D Kokkos_ARCH_HOPPER90=ON \
    -D CMAKE_CXX_COMPILER="$work/source/kokkos/bin/nvcc_wrapper"
cmake --build "$work/build" -j "$SLURM_CPUS_PER_TASK"
mkdir -p "$SLURM_SUBMIT_DIR/build"
install -m 755 "$work/build/src/athena" "$SLURM_SUBMIT_DIR/build/athenak-mpi"
sha256sum "$SLURM_SUBMIT_DIR/build/athenak-mpi"
ompi_info --parsable --all | grep -F 'mpi_built_with_cuda_support' || true
