#!/usr/bin/env bash
#SBATCH --job-name=ipf578_diag
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
for m in none libR libR+init; do
  $SING bash -c "source $VENV/bin/activate && export LD_LIBRARY_PATH=/usr/local/lib/R/lib:\$LD_LIBRARY_PATH && python -u $MOD/tools/diagnostics/time_libr_effect.py $m" 2>&1 | grep MODE
done
