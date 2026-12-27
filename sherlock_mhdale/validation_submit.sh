#!/bin/bash
set -euo pipefail
cd "$SCRATCH/mhd-ale-validation"
sha256sum -c manifest.sha256
bash -n validation_stage.sbatch
bash -n validation.sbatch
if [[ ! -s select.id ]]; then
    sbatch --parsable --dependency=afterany:57106812:57108051 validation_stage.sbatch select > select.id
fi
if [[ ! -s runs.id ]]; then
    sbatch --parsable --kill-on-invalid-dep=yes --dependency="afterok:$(cat select.id)" validation.sbatch > runs.id
fi
if [[ ! -s report.id ]]; then
    sbatch --parsable --kill-on-invalid-dep=yes --dependency="afterany:$(cat runs.id)" validation_stage.sbatch report > report.id
fi
cat select.id runs.id report.id
