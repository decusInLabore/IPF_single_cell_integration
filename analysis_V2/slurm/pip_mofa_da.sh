#!/usr/bin/env bash
#SBATCH --job-name=ipf578_pip
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# MOFAcell (muon/mofapy2) and scCODA (pertpy) - same versions as the template project 690; constraints = current venv
# freeze so that no installed package (scanpy, anndata, numpy, torch, liana, ...) is changed.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING bash -c "source $VENV/bin/activate && pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/ipf578_constraints.txt && \
  pip install -c /tmp/ipf578_constraints.txt 'muon==0.1.7' 'mofapy2==0.7.2' 'pertpy==0.10.0' && pip freeze > $PROJECT_DIR/envs/venv.lock"
$SING bash -c "source $VENV/bin/activate && python - <<'PY'
import inspect, importlib.metadata as im
for p in ['muon','mofapy2','mudata','pertpy','jax','numpyro','scanpy','anndata','numpy','liana','decoupler','scvi-tools','torch']:
    try: print('VERSION', p, im.version(p))
    except Exception as e: print('VERSION', p, 'MISSING')
import liana as li, muon as mu, decoupler as dc, pertpy as pt
for f in [li.multi.adata_to_views, li.multi.filter_view_markers, mu.tl.mofa, dc.pp.pseudobulk, dc.pp.filter_samples, pt.tl.Sccoda.prepare, pt.tl.Sccoda.run_nuts]:
    print('SIG', f.__qualname__, inspect.signature(f))
for k, f in [('progeny', lambda: dc.op.progeny(organism='human', top=500)), ('collectri', lambda: dc.op.collectri(organism='human')), ('hallmark', lambda: dc.op.hallmark(organism='human'))]:
    try: n = f(); print('NET', k, n.shape)
    except Exception as e: print('NET', k, 'FAILED', repr(e)[:300])
PY"
echo PIP_OK
