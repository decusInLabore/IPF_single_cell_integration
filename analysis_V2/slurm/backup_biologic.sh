#!/usr/bin/env bash
#SBATCH --job-name=ipf578_bak
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export SINGULARITYENV_PROJECT_DIR=$PROJECT_DIR SINGULARITYENV_BACKUP_STAMP=${BACKUP_STAMP:-20261122}
$SING Rscript $MOD/03_biologic/R/00_backup_old_entries.R
