# IPF_integration

Integrated single-cell RNA-seq re-analysis of idiopathic pulmonary fibrosis (IPF) lungs from three public studies:
GSE136831 (Adams et al. 2020), GSE135893 (Habermann et al. 2020) and GSE128033 (Morse et al. 2019). 79 lungs
(45 Control, 34 IPF), 279,738 cells, integrated with scANVI and annotated with 38 cell types.

* Interactive results: BioLOGIC project **IPF** - https://biologic.crick.ac.uk/IPF (Crick login)
* Code: this repository - https://github.com/FrancisCrickInstitute/IPF_integration

## Repository layout

| path | content |
|---|---|
| `analysis_V2/` | current analysis (python/scanpy re-rendering of the legacy R/Seurat analysis) |
| `analysis_V2/01_main_analysis/` | Quarto book + Jupyter notebooks: QC, ambient RNA, doublets, integration (QC option scans), cell types, markers |
| `analysis_V2/02_dge_analysis/` | pseudobulk DGE, ORA/GSEA, cell-cell communication (LIANA+, Tensor-cell2cell), proportions, Milo, MOFAcell |
| `analysis_V2/03_biologic/` | BioLOGIC viewer, website tables, web deploy, operational database rows |
| `analysis_V2/04_metaflux_analysis/` | METAFlux community metabolic flux analysis |
| `analysis_V2/notebook_sources/` | jupytext sources (`.py`) of all notebooks; `tools/build_notebooks.py` builds the `.ipynb` |
| `analysis_V2/slurm/` | Slurm job scripts (all compute runs on the Crick NEMO cluster) |
| `analysis_V2/claude_skills/` | transferable skill modules (`sc-*`, `general-*`) used to build this analysis |
| `design/` | design file `IPF578.design.yaml`, sample sheet, sample colours |
| `analyses/` | legacy R/Seurat analysis (V1) |

## Container (Apptainer / Singularity)

All notebooks, Quarto books and Slurm jobs run inside one container image: Ubuntu 22.04 with R 4.5.0, Python 3.10,
Quarto, Jupyter, renv and conda (definition file: `envs/r450.python310.ubuntu.22.04.def` in the project folder; source
https://github.com/decusInLabore/singularityInstance). Python packages come from a project venv and R packages from a
renv per book (see *Environment* below); the image itself stays unchanged.

### Inside the Crick (NEMO / CAMP file system)

The image is on the shared file system - nothing to download:

```bash
# on a login node or inside a Slurm job (never run analyses on the login node itself)
ml Apptainer/1.4.2                 # or: ml Singularity/3.6.4 (used by the job scripts in analysis_V2/slurm)
IMG=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif

# run a command
apptainer exec --bind /nemo:/nemo --bind /camp:/camp --bind /flask:/flask "$IMG" R --version

# interactive shell in the analysis folder
apptainer shell --bind /nemo:/nemo --bind /camp:/camp --bind /flask:/flask \
  --pwd /nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/578_scRNAseq_IPF_integration_GSE136831_GSE136831_GSE128033/scripts/IPF_integration/analysis_V2 "$IMG"

# Jupyter inside the container on a compute node (then tunnel the port)
srun --partition=ncpu --cpus-per-task=4 --mem=32G --time=08:00:00 --pty \
  apptainer exec --bind /nemo:/nemo --bind /camp:/camp --bind /flask:/flask "$IMG" \
  bash -c "source \$PROJECT_VENV/bin/activate && jupyter lab --no-browser --ip=\$(hostname) --port=8888"
```

The job scripts wrap this in `analysis_V2/slurm/lib/preamble.sh` (module, bind mounts, venv, renv paths, cache
folders, thread pinning), e.g.

```bash
cd analysis_V2
sbatch --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="03_load_qc 04_ambient_doublets" slurm/run_notebooks.sh
sbatch slurm/render_books.sh
```

### Outside the Crick (Docker Hub, account `boeings`)

The same image family is published on Docker Hub as `boeings/r450.python310.ubuntu.22.04`
(tags `2026.11` = `latest`, `2026.02`). Pull it into the project's `envs/` folder with Apptainer/Singularity:

```bash
# tagged
apptainer pull envs/r450.python310.ubuntu.22.04_2026.11.sif docker://boeings/r450.python310.ubuntu.22.04:2026.11

# pinned to the digest recorded for this analysis (envs/container_fingerprint.txt) - exact reproduction
apptainer pull envs/r450.python310.ubuntu.22.04_2026.11.sif \
  docker://boeings/r450.python310.ubuntu.22.04@sha256:224110de13b8c71294e0c37d544dd55e982d7187ce8a953ad952a9fdb59b1b2c

apptainer exec --bind /path/to/project:/path/to/project envs/r450.python310.ubuntu.22.04_2026.11.sif R --version
```

With Docker instead of Apptainer: `docker pull boeings/r450.python310.ubuntu.22.04:2026.11` and
`docker run --rm -it -v /path/to/project:/path/to/project boeings/r450.python310.ubuntu.22.04:2026.11 bash`.
Alternatively build the image from the definition file: `apptainer build r450.sif envs/r450.python310.ubuntu.22.04.def`.
On another HPC cluster replace the Crick bind mounts (`/nemo`, `/camp`, `/flask`), the Slurm partition (`ncpu`) and
the account (`u_babs`) in `analysis_V2/slurm/`.

The helper `analysis_V2/claude_skills/general-reproducible-analysis-environment/scripts/get_container.sh <project_dir> [tag]`
picks the Crick image when `/flask` is readable and otherwise pulls the Docker Hub image into `<project_dir>/envs/`;
it also records the sha256 and the Docker Hub digest.

### Environment

1. `cp envs/env.example.sh envs/env.$USER.sh`, set `CONTAINER_IMG`, `PROJECT_VENV` and the renv paths, `source` it.
2. Python venv (inside the container): `python3 -m venv $PROJECT_VENV && $PROJECT_VENV/bin/pip install -r envs/venv.lock`.
3. R packages per book (inside the container, in the book folder, e.g. `analysis_V2/04_metaflux_analysis`):
   `Rscript -e 'renv::restore()'`.
4. Notebooks are committed without outputs (`nbstripout`); commit with `analysis_V2/slurm/commit_v2.sh`.

## FAQs

### How do I run several Quarto (.qmd) chunks within an interactive R session so that I have all variables available for trouble shooting or development?

Use `rmarkdown::render("your.quarto.markdown.qmd", output_dir="../../../../html_local")`.
