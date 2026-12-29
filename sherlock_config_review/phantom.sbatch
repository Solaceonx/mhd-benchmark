#!/bin/bash -l
#SBATCH --job-name=mhd-tolh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=%x-%j.out
set -euo pipefail
base="$SCRATCH/mhd-moretests"
export SWEEP_BUNDLE="$base/sherlock_sweep" MHD_CODES="$SCRATCH/mhd-codes-sweep"
export MHD_RESULTS="$SCRATCH/mhd-tolh-$SLURM_JOB_ID"
mkdir "$MHD_RESULTS"
cd "$SWEEP_BUNDLE"
source jobs/common.sh
prepare_environment
prepare_codes
module load devel gcc/12.4.0
source "$HOME/.venvs/mhd-h5py/bin/activate"
cd "$MHD_RESULTS"
exe="$MHD_CODES/newcodes/phantom/tree/bin/phantom"
sha256sum "$exe" "$base/sherlock_newcodes/newcodes_run.py"
python3 - "$base/sherlock_newcodes/newcodes_run.py" <<'PY'
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
old='(("tmax", t_end), ("dtmax", dt_out))'
assert s.count(old)==1
Path("trial.py").write_text(s.replace(old,'(("tmax", t_end), ("dtmax", dt_out), ("tolh", float(os.environ["TRIAL_TOLH"])))'))
PY
for n in ${GRIDS:-64 128}; do
    for t in entropy fast_wave slow_wave alfven; do
        pair="1e-4 1e-6"
        if [[ $t == slow_wave || $t == entropy ]]; then pair="1e-6 1e-4"; fi
        for h in $pair; do
            dest="$MHD_RESULTS/$h/$t-phantom-sph-run-N$n-s42"
            mkdir -p "$dest"
            echo "Starting $dest at $(date)"
            TRIAL_TOLH="$h" python3 trial.py phantom sph "$SWEEP_BUNDLE/configs/$t.toml" "$n" "$dest/data" --exe "$exe" --mpi "" --geometry plane --repeats 1 --seed 42 --device "$(hostname)" --device-kind cpu
            grep -E 'tolh|use_divb_proj' "$dest/data/phantom_sph_r1/abel.in"
            python3 "$SLURM_SUBMIT_DIR/check.py" "$dest" "$h"
        done
    done
done
