#!/usr/bin/env bash
#SBATCH --job-name=ipf578_pip
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
# scCODA needs the pertpy 'coda' extra (arviz, toytree, ete); constraints keep all installed packages unchanged
$SING bash -c "source $VENV/bin/activate && pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/ipf578_constraints.txt && \
  pip install -c /tmp/ipf578_constraints.txt 'pertpy[coda]==0.10.0' && pip freeze > $PROJECT_DIR/envs/venv.lock"
$SING bash -c "source $VENV/bin/activate && cd $MOD && python - <<'PY'
import sys, inspect; sys.path.insert(0, 'lib')
from ipf578 import patch_pertpy_statsmodels; patch_pertpy_statsmodels()
import liana as li, muon as mu, decoupler as dc, pertpy as pt
print('pertpy import OK', pt.__version__); m = pt.tl.Sccoda(); print('Sccoda OK', type(m))
for f in [li.multi.adata_to_views, li.multi.filter_view_markers, mu.tl.mofa, dc.pp.pseudobulk, dc.pp.filter_samples, pt.tl.Sccoda.prepare, pt.tl.Sccoda.run_nuts, pt.tl.Sccoda.set_fdr]:
    print('SIG', f.__qualname__, inspect.signature(f))
for k, f in [('progeny', lambda: dc.op.progeny(organism='human', top=500)), ('collectri', lambda: dc.op.collectri(organism='human')), ('hallmark', lambda: dc.op.hallmark(organism='human'))]:
    try: n = f(); print('NET', k, n.shape, list(n.columns))
    except Exception as e: print('NET', k, 'FAILED', repr(e)[:300])
PY"
echo API_OK
