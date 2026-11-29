#!/usr/bin/env bash
#SBATCH --job-name=hp_ccc
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Expensive CCC caches of book 05 (scripts/ccc_cached.py), same arguments as chapter 08.  sbatch --export=ALL,STEP=by-sample|tensor [--time=2-00:00:00] slurm/ccc_cache.sh
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
STEP=${STEP:?set STEP}
export SINGULARITYENV_PROJECT_VENV=$VENV
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK NUMBA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export SINGULARITYENV_OMP_NUM_THREADS=$OMP_NUM_THREADS SINGULARITYENV_OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS SINGULARITYENV_MKL_NUM_THREADS=$OMP_NUM_THREADS SINGULARITYENV_NUMBA_NUM_THREADS=$OMP_NUM_THREADS
HP=$MOD/claude_skills/sc-HAS1-PLIN2-fib-deep-research
OUT=$PROJECT_DIR/workdir/analysis_V2/has1_plin2/full/ccc; mkdir -p $OUT
echo "== $(hostname) step=$STEP $(date)"
$SING bash -c "source $VENV/bin/activate && cd $MOD/05_has1_plin2_fibroblasts && python $HP/scripts/ccc_cached.py $STEP --object $PROJECT_DIR/data/anndata/IPF578_full.h5ad --workdir $OUT \
  --column cta_celltypes_including_HAS1_and_PLIN2_Fibs --sample-key sampleName --dataset-col meta_Dataset --datasets GSE136831,GSE128033 \
  --liana-skill $MOD/claude_skills/sc-cell-cell-communication-liana --custom-pairs HAS1-CD44,HAS1-HMMR,HAS3-CD44,HAS3-HMMR --layer lognorm --expr-prop 0.1 --min-cells 5 --workers 16 \
  --force-cell-types HAS1prog_high_Fibroblast,PLIN2pos_Fibroblast --upper-rank 10 --runs 3 --min-sample-frac 0.5"
echo "== done $(date)"
