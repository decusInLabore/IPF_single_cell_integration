#!/usr/bin/env bash
#SBATCH --job-name=ipf578_dbg
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -uo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export SINGULARITYENV_QUARTO_PYTHON=$VENV/bin/python
for v in A B C D; do
  t0=$SECONDS
  $SING bash -c "source $VENV/bin/activate && cd $MOD/02_dge_analysis && timeout 300 quarto render zz_dbg_$v.ipynb --to html > $MOD/slurm/logs/dbg_$v.log 2>&1"
  echo "VARIANT $v exit=$? seconds=$((SECONDS - t0))"
done
