#!/usr/bin/env bash
#SBATCH --job-name=ipf578_pip
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# LIANA 1.10.0 = last release supporting python 3.10 (container); cell2cell for Tensor-cell2cell.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING bash -c "source $VENV/bin/activate && pip install 'liana==1.10.0' cell2cell && pip freeze > $PROJECT_DIR/envs/venv.lock"
$SING bash -c "source $VENV/bin/activate && python - <<'PY'
import inspect, liana as li, cell2cell as c2c, scanpy, umap, numpy
print('VERSIONS liana', li.__version__, 'cell2cell', c2c.__version__, 'scanpy', scanpy.__version__, 'umap', umap.__version__, 'numpy', numpy.__version__)
for f in [li.mt.rank_aggregate.__call__, li.mt.rank_aggregate.by_sample, li.multi.df_to_lr, li.multi.to_tensor_c2c]:
    print('SIG', f.__qualname__, inspect.signature(f))
print('DOC df_to_lr', (li.multi.df_to_lr.__doc__ or '')[:2500])
print('DOC to_tensor_c2c', (li.multi.to_tensor_c2c.__doc__ or '')[:1500])
print('SIG c2c pipeline', inspect.signature(c2c.analysis.run_tensor_cell2cell_pipeline))
print('RESOURCES', li.resource.show_resources())
print('PL', [x for x in dir(li.pl) if not x.startswith('_')])
PY"
echo PIP_OK
