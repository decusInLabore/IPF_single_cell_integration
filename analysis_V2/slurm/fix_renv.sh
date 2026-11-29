#!/usr/bin/env bash
#SBATCH --job-name=ipf578_renvfix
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
$SING Rscript tools/renv_fix_book.R "$MOD/01_main_analysis" "celda,scDblFinder,DropletUtils,SingleCellExperiment,Matrix,BiocParallel,msigdbr,Seurat,data.table"
$SING Rscript tools/renv_fix_book.R "$MOD/02_dge_analysis" "glmGamPoi,fgsea,msigdbr,SingleCellExperiment,Matrix,BiocParallel,data.table"
