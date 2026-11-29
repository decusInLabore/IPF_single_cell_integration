#!/usr/bin/env bash
#SBATCH --job-name=ipf578_renv_mf
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export MAKEFLAGS="-j8"
$SING Rscript tools/renv_metaflux.R "$MOD/04_metaflux_analysis"
