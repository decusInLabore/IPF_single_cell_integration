# sc-HAS1-PLIN2-fib-deep-research

Skill module: can a rare state from one single-cell reference dataset (here HAS1-high / PLIN2+ fibroblasts, GSE135893) be identified in the other cohorts of an
integrated object, and what to annotate when it cannot. Project 578 (whole-cell scRNA-seq, GSE136831 + GSE128033 vs the GSE135893 cells in the object) is the primary
example; the single-nucleus run of project 632 is kept as a documented prior example. Read `SKILL.md` first. All compute runs on the Crick NEMO cluster (Slurm).

| path | content |
|---|---|
| `SKILL.md` | procedure, thresholds, gotchas, worked examples (578 to be filled after the run; 632 prior example) |
| `params.yaml` | parameter template (project 578 values; design-file key `has1_plin2`) |
| `requirements.md` | package versions of the cluster environment and compute |
| `scripts/rare_state_core.py` | transferable functions (audit, null scores, enrichment, gate, programme labels, CIEDE2000 colours); `--demo` |
| `scripts/ccc_cached.py` | restart-proof per-sample LIANA scores and Tensor-cell2cell (Slurm) |
| `reference/HAS1_PLIN2_fib_markers.csv` | tiered marker table (73 rows) |
| `reference/HAS1_PLIN2_fib_signatures.yaml` | table-only signatures; detection-aware sets are written by chapter 02; 632 sets under `prior_example_632` |
| `reference/HAS1_PLIN2_literature_table.csv`, `_references.csv` | literature claims (verbatim excerpts, `excerpt_verified_fulltext` flag) and references |
| `reference/HAS1_PLIN2_programme_colors.csv` | colours of the new states (written by chapter 05; empty until the gate decision), 632 colours in `..._632_example.csv` |
| `reference/decision_log.md` | decisions of project 578 with dates; `decision_log_632_example.md` for the prior example |

Project 578 book: `analysis_V2/05_has1_plin2_fibroblasts/` (sources `analysis_V2/notebook_sources/05_has1_plin2_fibroblasts/`; design file section `has1_plin2`).
Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
