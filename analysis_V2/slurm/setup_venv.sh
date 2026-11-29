#!/usr/bin/env bash
#SBATCH --job-name=ipf578_venv
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Creates the project venv inside the container and installs the analysis stack (general-reproducible-analysis-environment).
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
SK=$MOD/claude_skills/general-reproducible-analysis-environment/scripts   # repo copy of the skill (self-contained)
$SING bash -c "export PROJECT_VENV=$VENV; bash $SK/create_venv.sh"
$SING bash -c "source $VENV/bin/activate && pip install \
  'scanpy[leiden]' anndata geosketch harmonypy bbknn 'scvi-tools' 'scib-metrics' celltypist decoupler \
  itables plotnine seaborn openpyxl pyyaml papermill scikit-misc adjustText tabulate cairosvg 'nf-metro==0.7.2' 'umap-learn==0.6.0' \
  igraph leidenalg pyarrow fast_matrix_market && pip freeze > $PROJECT_DIR/envs/venv.lock"
$SING bash -c "source $VENV/bin/activate && python -c 'import scanpy,scvi,scib_metrics,bbknn,harmonypy,celltypist,decoupler,rpy2,anndata2ri,itables,plotnine; print(\"scanpy\",scanpy.__version__,\"scvi\",scvi.__version__,\"scib\",scib_metrics.__version__)'"
$SING Rscript -e 'cat(R.version.string,"\n"); print(.libPaths()); for(p in c("glmGamPoi","celda","scDblFinder","fgsea","msigdbr","SingleCellExperiment","ComplexHeatmap","Seurat","renv")) cat(p, as.character(packageVersion(p)),"\n")'
echo SETUP_OK
