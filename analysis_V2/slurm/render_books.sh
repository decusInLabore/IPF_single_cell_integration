#!/usr/bin/env bash
#SBATCH --job-name=ipf578_render
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Render the Quarto books from the executed notebooks (inside the container), then run the house report check.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export SINGULARITYENV_QUARTO_PYTHON=$VENV/bin/python SINGULARITYENV_PROJECT_VENV=$VENV
export SINGULARITYENV_IPF578_USE_GEOSKETCH=${IPF578_USE_GEOSKETCH:-}
$SING bash -c "source $VENV/bin/activate && python $MOD/tools/make_mode_banner.py"
CHK=$MOD/claude_skills/general-html-report-style/style/check_report.py
$SING bash -c "source $VENV/bin/activate && cd $MOD/01_main_analysis && bash render_book.sh"
$SING bash -c "source $VENV/bin/activate && cd $MOD/02_dge_analysis && quarto render"
if [ -f $MOD/04_metaflux_analysis/03_metaflux_compartments.ipynb ]; then
  $SING bash -c "source $VENV/bin/activate && cd $MOD/04_metaflux_analysis && quarto render"
fi
if [ -f $MOD/05_has1_plin2_fibroblasts/00b_literature_and_markers.ipynb ]; then
  $SING bash -c "source $VENV/bin/activate && cd $MOD/05_has1_plin2_fibroblasts && bash render_book.sh"
fi
for b in 01_main_analysis 02_dge_analysis 04_metaflux_analysis 05_has1_plin2_fibroblasts; do
  [ -d $PROJECT_DIR/html_local/analysis_V2/$b ] || continue
  $SING bash -c "source $VENV/bin/activate && python $CHK $PROJECT_DIR/html_local/analysis_V2/$b --quarto $MOD/$b/_quarto.yml" || echo "CHECK_FAILED $b"
done
echo RENDER_DONE
