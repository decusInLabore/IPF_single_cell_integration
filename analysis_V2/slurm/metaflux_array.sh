#!/usr/bin/env bash
#SBATCH --job-name=ipf578_metaflux
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%A_%a.out
#SBATCH --error=slurm/logs/%x.%A_%a.err
# One METAFlux community model per sample (book 04_metaflux_analysis, chapter 02).
#   sbatch --array=1-<n>%20 --export=ALL,RUN_DIR=<workdir/analysis_V2/metaflux/geosketch> slurm/metaflux_array.sh
#   smoke test: sbatch --array=1 --export=ALL,RUN_DIR=...,NBOOT=3 slurm/metaflux_array.sh
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export OMP_NUM_THREADS=1
$SING bash -c "cd $MOD/04_metaflux_analysis && Rscript R/run_metaflux_sample.R $RUN_DIR $SLURM_ARRAY_TASK_ID ${NBOOT:-}"
