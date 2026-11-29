# Requirements - sc-HAS1-PLIN2-fib-deep-research

Checked 2026-11-28 in the project 578 house environment: container `r450.python310.ubuntu.22.04.v3.sif` with the venv `ipf578_single_cell_venv_310`
(Python) and the shared R library of the Slurm preamble (`slurm/lib/preamble.sh`, R 4.5.0). Versions below were read from that environment.

| package | version | use |
|---|---|---|
| python | 3.10.12 | |
| scanpy / anndata | 1.11.5 / 0.11.4 | subclustering, I/O |
| numpy / pandas / scipy | 2.2.6 / 2.3.3 / 1.15.3 | scores, nulls |
| statsmodels | 0.15.0 | BH, OLS |
| celltypist | 1.7.1 | reference transfer, LODO |
| scvi-tools / torch | 1.3.3 / 2.14.1 | scANVI / scArches cross-check (CPU about 20 min; cache the predictions) |
| decoupler | 2.1.4 | AUCell, PROGENy, CollecTRI ULM |
| liana / cell2cell / tensorly | 1.10.0 / 0.9.0 / 0.9.0 | CCC, Tensor-cell2cell |
| kneed | 0.9.0 | elbow of the tensor rank |
| plotnine / itables / openpyxl | 0.15.9 / 2.9.1 / 3.1.5 | figures, report tables |
| fast_matrix_market | 1.7.6 | pseudobulk matrices for R |
| R | 4.5.0 | |
| edgeR / limma | 4.8.2 / 3.66.0 | reference and project pseudobulk DE |
| lme4 | 2.0.1 | abundance GLMM |
| fgsea / BiocParallel / Matrix / data.table | 1.34.2 / 1.42.2 / 1.7.3 / 1.18.4 | enrichment |
| glmGamPoi | 1.14.3 | optional: book-02 DGE method; edgeR QL is the method of this module (calibrated against it in chapter 07) |
| renv | 1.3.1 (in the R library) | `renv.lock` written by the last cell of every notebook |

Not installed (checked): jupytext in the venv (use `tools/build_notebooks.py` and `ast` for syntax checks), lmerTest (not used).

Compute: all of it on the cluster (Slurm, partition `ncpu`, account `u_babs`; 32 CPUs / 256 GB per notebook job via `slurm/run_notebooks.sh`).
Expected order of magnitude on the full object (6,560 discovery fibroblast-lineage cells, 9,674 with GSE135893): chapters 00b-02 minutes to tens of minutes
(02 loads the 17 GB object), 03 a few minutes, 04 up to about 40 minutes (CellTypist LODO, scANVI surgery on CPU, cached), 05 about 10 minutes (safety copy + md5
of 17 GB + write), 06-07 minutes, 08 hours (consensus per condition with 1,000 permutations, per-sample scores, Tensor-cell2cell; every step cached), 09 minutes.
Internet: PROGENy / CollecTRI (OmniPath) and the LIANA resource are fetched once and cached as `net_*.csv`; check that the compute node can reach OmniPath
or seed the cache from the login node.
