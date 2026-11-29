#!/usr/bin/env bash
#SBATCH --job-name=ipf578_diag
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING bash -c "source $VENV/bin/activate && python -u $MOD/tools/diagnostics/${DIAG:-time_integration_steps.py}"
