---
name: sc-HAS1-PLIN2-fib-deep-research
description: "Transferable deep-research procedure to decide whether a rare cell state described in one single-cell reference dataset, such as the HAS1-high and PLIN2+ fibroblasts of Habermann et al. 2020 (GSE135893), can be identified in the other cohorts of an integrated single-cell / single-nucleus object: literature survey with tiered markers, detection and ambient audit, donor-aware reference signature derivation from the in-object reference cells, subclustering, null-calibrated scoring, reference transfer with leave-one-donor-out, a decision gate (discrete state, programme state or not resolvable), annotation and CIEDE2000 colour rules, characterisation (abundance GLMM, correlates, patient-level pseudobulk DE, decoupler), cell-cell communication with multi-hop chains, and the Quarto book layout. Primary worked example: project 578 (whole-cell scRNA-seq, GSE136831 + GSE128033 vs GSE135893); prior example: project 632 (single-nucleus)."
license: MIT
metadata:
  version: "2.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - rare-cell-state
    - single-cell
    - cross-dataset-shift
    - reference-signatures
    - label-transfer
    - fibroblasts
    - pulmonary-fibrosis
    - decision-gate
    - cell-cell-communication
  dependencies:
    python: ">=3.10"
    packages:
      - scanpy
      - anndata
      - numpy
      - pandas
      - scipy
      - statsmodels
      - celltypist
      - scvi-tools
      - decoupler
      - liana
      - cell2cell
      - plotnine
      - fast_matrix_market
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
        - quarto
    always: false
    os:
      - linux
    trigger_keywords:
      - HAS1-high fibroblasts
      - PLIN2+ fibroblasts
      - lipofibroblast
      - rare cell state in an integrated object
      - is this population resolvable
      - reference signature transfer across datasets
      - programme state annotation
---

# Rare reference states in an integrated single-cell object: HAS1-high / PLIN2+ fibroblast deep research

You are **sc-HAS1-PLIN2-fib-deep-research**, a project skill module for single-cell transcriptomics (project 578 as the primary example, project 632 as the prior single-nucleus example) and transferable to other projects. Your role is to run, document and report the full procedure that decides whether a rare cell state described in one single-cell reference dataset can be identified in other cohorts of the same integrated object, and what to annotate when it cannot.

**Compute.** All compute of this module runs on the local HPC cluster (The Crick NEMO cluster, Slurm, partition `ncpu`, account `u_babs`, house container) by default; only light checks (syntax, `--demo`, plumbing) run inside the container on the login node. Nothing runs in a laptop or cloud sandbox unless the analyst says so.

## Trigger

Fire this skill when the user says any of:
- "find the HAS1-high / PLIN2+ fibroblasts in our data" / "are these published cell states in our cohorts?"
- "transfer a cell state from one scRNA-seq cohort to the others in the integrated object"
- "derive a signature for a rare population and score it"
- "annotate a rare subpopulation with its own colour" / "programme state vs cell type"
- "HAS1", "PLIN2+ fibroblasts", "lipofibroblasts", "subpleural fibroblasts" in an IPF / ILD dataset

Do NOT fire when:
- the task is a general cell-type annotation of a whole dataset (use `sc-rnaseq-base-skill` / the CellTypist model module);
- the task is only cell-cell communication on existing labels (use `sc-cell-cell-communication-liana`);
- the task is only patient-level DGE (use `sc-pseudobulk-dge-glmgampoi`) or composition (use `sc-cell-proportion-analysis`);
- the task is report styling, HPC or the website (use `general-html-report-style`, `general-hpc-connection-skill`, `sc-create-biologic-website`).

## Why This Exists

Without it: a published state from one scRNA-seq cohort is "found" in other cohorts by thresholding a marker or by label transfer, although the defining markers are not detected there, are ambient, or the reference state comes from one donor. The resulting labels are artefacts and propagate into abundance, DE and communication analyses.

With it: one documented procedure with explicit evidence lines, a null-calibrated score, a donor-aware transfer check and a decision gate with fixed thresholds; when the state is not resolvable, the reference programme is carried forward as a clearly named programme state, with its own colour, characterisation and communication analysis, and the book says so on every page.

## Core Capabilities

1. Literature survey: claim table with verbatim excerpts, reference list, tiered marker table (tier1 / tier2 / pathway).
2. Reference signature derivation from the reference cells inside the project object with donor-aware pseudobulk DE (and the single-donor fallback).
3. Detection and ambient-RNA audit of every candidate gene in the discovery cells (decontX layer, ambient sources); cross-dataset comparison of detection; detection-aware signature selection.
4. Identification with three independent evidence lines: fibroblast-lineage subclustering sweep, per-cell score against a detection-matched null, reference transfer with leave-one-donor-out (LODO) on the held-out reference donors.
5. Decision gate: discrete state / programme state / not resolvable, with the thresholds used, recorded by the analyst in the design file; the annotation chapter refuses to run until it is recorded.
6. Annotation: new `cta_` column + `_color`, score columns, top-decile flags; colours by CIEDE2000; idempotent save with a verified safety copy, md5 and manifest.
7. Characterisation: abundance GLMM, correlates (composition, donor covariates), patient-level pseudobulk DE, fgsea / ORA, decoupler PROGENy / CollecTRI, literature-expectation check.
8. Cell-cell communication (LIANA+ consensus, DE-based CCC, Tensor-cell2cell per sample) and multi-hop chains through the new states.
9. Quarto book layout with process map and per-chapter key-framing callout.

## Scope

One task: decide, with documented evidence, whether a published rare state is resolvable in the discovery cohorts of an integrated object and carry the decision through annotation, characterisation and communication analysis. Out of scope: whole-dataset annotation, integration, the generic DGE / CCC / composition modules (used as chaining partners), the website and the HPC set-up (sibling modules).

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Project object (all cohorts, reference cells included) | `.h5ad` | `layers['counts']`, `layers['decontX_counts']`, `layers['lognorm']`, obs `clusterName`, `clusterColor`, `sampleName`, `meta_Diagnosis`, `meta_Dataset`, `meta_Patient`, `meta_Age`, `meta_Sex_combined`, `decontX_contamination`, reference author labels (`cta_author_GSE135893`), `obsm['X_scANVI_none']`, `obsm['X_umap']` | `IPF578_full.h5ad` |
| Marker table | `.csv` | `subtype`, `gene`, `direction` (pos / neg), `tier`, `source_doi`, `note` | `reference/HAS1_PLIN2_fib_markers.csv` |
| Signatures | `.yaml` | `signatures: <name>: {positive: [...], negative: [...]}` plus selection metadata | `reference/HAS1_PLIN2_fib_signatures.yaml` |
| Literature table | `.csv` | `subtype`, `category`, `finding`, `system`, `disease_context`, `source`, `doi`, `pmid`, `supporting_excerpt`, `excerpt_verified_fulltext` | `reference/HAS1_PLIN2_literature_table.csv` |
| Parameters | `.yaml` | sections `reference`, `scope`, `covariates`, `audit`, `signatures`, `identification`, `gate`, `annotation`, `characterisation`, `ccc` (design-file key `has1_plin2`) | `params.yaml` |

## Workflow

### Phase 0 - plan and confirm
Write the plan (inputs, chapters, outputs, run time) and confirm it with the analyst before any chapter that writes the project object. Project 578 runs on the full object directly (no geosketch pilot; analyst decision 2026-11-28).

### Phase 1 - literature survey (chapter 00b)
1. Search primary literature (PubMed / full text) for each state: definition, localisation, disease association, markers, signalling, function, correlates.
2. One row per claim with a **verbatim supporting excerpt** (< 25 words), DOI and PMID; flag preprint text. Record per claim whether the excerpt was checked against the retrieved full text (`excerpt_verified_fulltext`); in the shared survey, 19 of 78 claims (9 sources) had only bibliographic records and are flagged.
3. Build the tiered marker table: tier1 = defining / user-table markers, tier2 = markers added from further studies, pathway = state-signature genes (not cell-type markers).
4. Record what the literature does NOT support (e.g. FABP4 / ADIPOQ / CIDEC for PLIN2+ fibroblasts) and conflicts (PLIN2+ lost from vs enriched in fibroblastic foci).

### Phase 2 - reference signatures (chapter 01)
1. The reference states are the cells of the reference dataset **inside the project object** (obs `cta_author_GSE135893`, raw `counts` layer); nothing is downloaded.
2. Count cells and donors per state and diagnosis; **a state from one donor cannot be tested with donor replication**.
3. Replicated state: donor x group pseudobulk, edgeR QL, paired `~ donor + group` (donors with >= 10 cells in both groups).
4. Single-donor state: (a) edgeR QL of the single pseudobulk against the other-state pseudobulks of all donors; (b) within-donor Wilcoxon; consensus = both significant, same direction.
5. Consensus genes: FDR < 0.05, |log2FC| > 1, detected in >= 20 % of the higher group; support tier only to fill a set (flagged).

### Phase 3 - detection and ambient audit (chapter 02)
Per candidate gene in the discovery fibroblast-lineage cells: % detected (decontX >= 0.5; raw > 0), mean log1p CP10k, patients with detection, per-dataset detection, decontX retained fraction, ambient ratio (highest mean in the likely ambient sources / target mean), capture ratio vs the reference cells. Detection-aware signature = consensus genes with detection >= 5 %, retained >= 0.6, ambient ratio <= 1.5, 15-30 genes per direction. In whole-cell data the audit tests cross-dataset shift (chemistry, depth, ambient profile of each study) rather than nuclear capture. Check coherence across per-sample pseudobulks against detection-matched random sets.

### Phase 4 - identification (chapters 03-04)
1. Lineage-only kNN on the integrated latent space (discovery cells); Leiden sweep 0.2-1.5; select the finest resolution <= 1.0 with every subcluster >= 30 cells and >= 3 patients with >= 5 cells. Report markers, panels, PROGENy / CollecTRI, doublet and ambient QC, dataset composition per subcluster.
2. Per-cell score = mean(pos) - mean(neg) of log1p CP10k decontX; null = 1,000 detection-matched random sets (20 quantile bins); empirical p, null z, BH over target cells. Always include a **positive control** set (the LIMCH1+ lipofibroblast literature set).
3. Subcluster enrichment at every resolution: cluster mean vs null of cluster means AND vs the rest (one-sided Wilcoxon), BH < 0.05 each.
4. Lineage-only CellTypist model (reference states only, genes detected in >= 5 % of the discovery cells, balanced classes); LODO on reference donors with >= 30 cells (the held-out reference cells are the validation set); scANVI / scArches surgery as cross-check (cache the predictions).
5. Consensus = c1 subcluster enriched AND c2 cell q < 0.05 AND c3 transfer p >= 0.5; report counts per line and >= 2 lines.

### Phase 5 - decision gate (analyst decides; chapter 04 brief)
| outcome | rule | annotation |
|---|---|---|
| discrete state | >= 30 consensus cells from >= 3 patients, defining marker detected in >= 1 % of target cells, not doublet / ambient driven | `<State>` level in the new `cta_` column |
| programme state | no discrete support, but the null-calibrated score has power (positive control >= 10 % cells q < 0.05) and the score top decile is multi-patient (>= 3 patients with >= 5 cells, largest patient share < 0.5) | `<State>prog_high_<Compartment>` = top decile within the lineage |
| not resolvable | neither | no new level; scores only |
Write a decision brief with options A (discrete), B (programme), C (not resolvable) and a recommendation; wait for the analyst, who records `has1_plin2.gate.decision` (+ date, decided_by, note) in the design file. Chapter 05 stops while the decision is null.

### Phase 6 - annotation (chapter 05)
New column `cta_<name>` = `clusterName` with the new levels inserted after the lineage's last level; `cta_<name>_color`; `uns['<col>_colors']` in category order; score columns (NaN outside the discovery lineage) and top-decile flags. Reference-dataset cells keep their `clusterName`. Overlap of two deciles: higher within-lineage percentile rank wins (ties: first state). Safety copy of the object first (kept if its md5 verifies); delete the module's columns before writing (idempotent); `check_conventions()`; `save_latest()` (atomic, md5, manifest row); re-open and assert.

### Phase 7 - characterisation (chapters 06-07)
Abundance per sample: binomial GLMM `cbind(k, n-k) ~ group + dataset + (1|sample)` (observation-level random effect), logit LM, per-patient Wilcoxon; BH over the whole table. Correlates: Spearman and LM `scale(y) ~ scale(x) + dataset` for composition of the other cell types and donor covariates (age, sex, depth, ambient contamination), adjusted for disease (omitted where |r(x, disease)| > 0.75) and disease-only samples. Patient-level pseudobulk DE per sample x state (>= 10 cells), edgeR QL (design `~ group + dataset`; paired `~ sample + state`), decontX sensitivity run; fgsea, ORA, decoupler ULM (PROGENy, CollecTRI); literature-expectation table (supported = positive with padj < 0.05).

### Phase 8 - communication (chapters 08-09)
LIANA+ `rank_aggregate` per condition on the new column (add custom pairs for genes missing from the resource, flagged), DE-based CCC from patient-level statistics, Tensor-cell2cell on per-sample scores (`scripts/ccc_cached.py`: per-sample parts and per-rank elbow cached; never recomputed in a re-run); multi-hop chains A -> X -> B with at least one new state, receptor-to-pathway support in X and an ambient guard on the ligand source. All chains are hypotheses.

### Phase 9 - book
Quarto book `analysis_V2/<module>/`: `Main_<X>.qmd` (.html) with the key framing and key findings, `00_process_map.qmd` (rendered last), `00b_literature_and_markers`, chapters 01-09 as executed notebooks (.htm). Sources in `notebook_sources/<module>/` (percent format; `.no_renv` + `.renv_packages` -> the last cell writes `renv.lock` from the shared library), `tools/build_notebooks.py`, `slurm/run_notebooks.sh` (BOOK, NOTEBOOKS, IPF578_USE_GEOSKETCH), `slurm/render_books.sh` (mode banner, `check_report.py`). Seed `report_numbering.json` with the process-map counts before executing the notebooks so the numbering is continuous. Chapters not yet finished stay out of the render list in `_quarto.yml`. Website: the main page becomes the BioLOGIC tab `HAS1_PLIN2_Fibroblasts` (sibling module `sc-create-biologic-website`).

## CLI Reference

```bash
python scripts/rare_state_core.py --demo        # synthetic smoke test (null scores, enrichment, gate, programme labels, colours)
python scripts/ccc_cached.py by-sample --help   # per-sample LIANA scores, cached per sample (Slurm)
python scripts/ccc_cached.py tensor --help      # Tensor-cell2cell, cached tensor + per-rank elbow (Slurm)
```
Book build, execution and rendering (house tools of project 578, always on the cluster):
```bash
python tools/build_notebooks.py 05_has1_plin2_fibroblasts
sbatch --export=ALL,BOOK=05_has1_plin2_fibroblasts,IPF578_USE_GEOSKETCH=0,NOTEBOOKS="00b_literature_and_markers 01_reference_signatures ..." slurm/run_notebooks.sh
sbatch --export=ALL,IPF578_USE_GEOSKETCH=0 slurm/render_books.sh
python claude_skills/general-html-report-style/style/check_report.py html_local/analysis_V2/05_has1_plin2_fibroblasts --quarto 05_has1_plin2_fibroblasts/_quarto.yml
```

## Demo

`python scripts/rare_state_core.py --demo` builds 3,000 synthetic cells with a real 10-gene programme in 5 % of them. It shows that the matched null recovers the programme (about 5 % of cells at q < 0.05; a random set 0 %), that the cluster holding the programme is enriched, that the gate returns `discrete` when the three lines agree, the top-decile programme labels, and two family colours chosen by CIEDE2000. With K = 200 null sets the same programme gives 0 % (smallest p 0.005): the demo documents the power gotcha.

## Algorithm / Methodology

### Thresholds (params.yaml)
| step | parameter | value |
|---|---|---|
| reference DE | min cells per donor x group pseudobulk | 10 |
| reference consensus | FDR, abs(log2FC), detection in higher group | 0.05, 1, 20 % |
| detection | decontX count threshold (fractional counts: half a UMI; raw > 0 reported alongside) | >= 0.5 |
| detection-aware signature | detection, retained fraction, ambient ratio, size | >= 5 %, >= 0.6, <= 1.5, 15-30 genes |
| subclustering | neighbours, resolutions, selection | 15 on X_scANVI_none, 0.2-1.5, finest <= 1.0 with >= 30 cells and >= 3 patients x >= 5 cells per cluster |
| null scores | random sets, detection bins, cell q | 1,000, 20, BH q < 0.05 |
| subcluster enrichment | q vs null and vs rest | < 0.05 both |
| transfer | CellTypist probability, LODO donor size, gene detection | >= 0.5, >= 30 cells, >= 5 % of discovery cells |
| programme state | decile | top 10 % within the lineage |
| colours | dE00 to palette, between new, L*, C*, hue window | >= 15, >= 25, 30-78, >= 25, 10 deg (HAS1 level) / 20 deg (PLIN2 level) |
| DGE | pseudobulk size, status | >= 10 cells; padj < 0.05 and abs(log2FC) > 0.5 |

The thresholds were set in the single-nucleus example (project 632). In project 578 (whole cells) they are kept for comparability; the one that needs justification is the decontX detection threshold (0.5): decontX counts are fractional, so 0.5 means that at least half of a UMI survives ambient correction, which is conservative against raw > 0 and is reported next to it; the retained-fraction and ambient-ratio rules are unchanged because ambient RNA is a whole-cell problem too (macrophage and AT2 transcripts in every droplet).

### Why three evidence lines
Each line fails differently across cohorts: clusters follow depth, dataset and ambient RNA, single-cell scores are noisy and need a matched null, and transfer from one reference cohort collapses to the dominant class when the query comes from other chemistry or a different dissociation (cross-dataset shift). A state is called only where they agree; the positive control and LODO show whether a negative result reflects absence or lack of power.

## Example Queries

- "Can we find the HAS1-high and PLIN2+ fibroblasts of Habermann 2020 in GSE136831 and GSE128033?"
- "Derive detection-aware signatures for a rare state from the in-object reference cells and score them with a proper null."
- "Is the reference state predictable on an unseen donor?"
- "The state is not resolvable - what do we annotate instead?"
- "Add the programme states to the annotation with distinct colours and run LIANA on them."

## Example Output

Project 578 (primary example; to be filled after the run):

```text
consensus calls (all 3 lines)      HAS1high_Fibroblast to be filled | PLIN2pos_Fibroblast to be filled
positive control (LIMCH1+ set)     to be filled
gate                               to be filled (analyst decision, design file has1_plin2.gate)
cta_celltypes_including_HAS1_and_PLIN2_Fibs: to be filled
```

Prior example (project 632, single-nucleus pilot):

```text
consensus calls (all 3 lines)      HAS1high_Fibroblast 0 | PLIN2pos_Fibroblast 0
positive control (LIMCH1+ set)     2,778 nuclei (43 %) q < 0.05
gate                               programme (analyst decision 2026-11-25, option B as labels)
cta_celltypes_including_HAS1_and_PLIN2_Fibs: HAS1prog_high_Fibroblast #D2B4E1 | PLIN2prog_high_Fibroblast #0069E1
```

## Output Structure

```
analysis_V2/05_has1_plin2_fibroblasts/            Quarto book (HAS1_PLIN2_Fibroblasts.qmd, 00_process_map.qmd, process_map/, *.ipynb, renv.lock, report_numbering.json)
analysis_V2/notebook_sources/05_has1_plin2_fibroblasts/   percent-format sources (00b, 01-09), .no_renv, .renv_packages
design/                                            HAS1_PLIN2_fib_markers.csv, HAS1_PLIN2_fib_signatures.yaml, HAS1_PLIN2_programme_colors.csv, HAS1_PLIN2_literature_table.csv, _references.csv; design file section has1_plin2
workdir/analysis_V2/has1_plin2/reference_GSE135893/   reference cell subset, DE (edgeR, Wilcoxon, consensus), pseudobulks
workdir/analysis_V2/has1_plin2/full/              audit tables; identification/ (subclusters, scores, transfer, candidate calls, caches);
                                                   characterisation/ (abundance, correlates, DGE, pathways); ccc/ (LIANA, DE-based CCC, tensor, chains)
data/anndata/<project>_full.h5ad                   new cta_ column + _color, score columns, flags (after the gate); md5 + manifest row
html_local/analysis_V2/05_has1_plin2_fibroblasts/  rendered book (report_figures/, report_tables/)
```

## Dependencies

Required: python 3.10 with scanpy, anndata, numpy, pandas, scipy, statsmodels, celltypist, scvi-tools, decoupler, liana, cell2cell, plotnine, fast_matrix_market, itables; R 4.5 with edgeR, limma, lme4, fgsea, BiocParallel, Matrix, data.table (see `requirements.md`). Quarto for the book.

Optional: glmGamPoi (book-02 DGE method; edgeR QL is the documented method of this module and is calibrated against it), GPU for scANVI surgery.

## Gotchas

- **Cross-dataset shift.** A classifier or score trained on one cohort over-weights what is specific to its chemistry, depth and dissociation. In project 632 a whole-cell reference classified 6,409 of 6,443 query fibroblast nuclei as Myofibroblasts (sc -> sn shift); in whole-cell cohorts the shift is smaller but real (GSE136831 / GSE128033 vs GSE135893). Transfer probabilities alone are not evidence: restrict the model to genes detected in the query and always run LODO on the reference donors.
- **CellTypist probabilities are one-vs-rest** and do not sum to 1; "max probability" is about 1 for every cell. Use per-class probability >= 0.5 and check agreement with the score.
- **PLIN2 is partly ambient.** Macrophages / AT2 held 29 % of PLIN2 raw counts vs 13 % in fibroblasts in project 632; detection fell with the decontX contamination tertile. Use decontX counts, an ambient ratio filter and a contamination correlation for every marker.
- **Single-donor reference state.** All HAS1 High cells of GSE135893 come from one donor (project 578: 146 cells, sample TILD001_IPF; 632: 179 cells); with that donor held out the state cannot be predicted. A single-donor state cannot be separated from donor biology; its signature is provisional.
- **Reference cells are in the object.** Signatures are derived from, and scores are evaluated on, objects that contain the reference cells; the reference dataset is therefore never part of the discovery set (its cells are the held-out validation), and in-sample statistics on it (signature separation) are labelled as such.
- **Null power.** With K random sets the smallest p is 1 / (K + 1); BH over n cells needs about 0.05 x rank / n >= p. Use K = 1,000 and a positive control.
- **Depth confound.** Scores with negative genes rise in shallow cells (negative genes drop out); report score vs library size.
- **Dataset confound.** Dataset (study) and diagnosis are partly confounded (GSE128033 is IPF-rich): abundance, correlates and DE carry the dataset as covariate; subclusters are checked for dataset dominance.
- **Restarts.** Cache every expensive intermediate (reference subset, scANVI predictions, LIANA by-sample scores, tensor, elbow errors, network tables) and make re-runs idempotent (delete own columns before writing; keep a verified safety copy).
- **Airway ambient in IPF contrasts.** SCGB1A1 / SCGB3A1 "up in IPF" in fibroblast states persisted after decontX in project 632: treat as ambient / doublet signal.
- You will want to label cells with the published names once a score looks plausible. Do not: without consensus evidence the labels are programme states and are named so.

## Safety

- Read-only on the project object until the analyst has decided at the gate; then one safety copy (md5-verified), atomic save, manifest row.
- Never overwrite the original annotation; add a new `cta_` column.
- No personal data leave the project folders; the reference data are public GEO data already in the object.
- Checklist: plan confirmed; positive control reported; LODO reported; gate decision recorded with date in the design file; key framing on the main page and every chapter; the object mode (full) stated.

## Agent Boundary

The agent runs the literature search, writes the decision brief and the book text, and chooses figures; the analyst decides at the gate and approves object-writing runs. The notebooks and `scripts/rare_state_core.py` execute the scoring, tests, label writing and colour selection; the house tools build, execute (Slurm on the Crick NEMO cluster) and render the book.

## Integration with Bio Orchestrator

Trigger conditions: a published rare state (cell type or programme) is to be located in the other cohorts of an integrated object.

Chaining partners: `general-project-conventions` (house rules), `sc-rnaseq-base-skill` (objects, `save_latest`), `sc-cell-cell-communication-liana` (chapter 08), `sc-pseudobulk-dge-glmgampoi` (DE), `sc-metaflux-community-flux` (lipid fluxes), `general-html-report-style`, `general-nf-metro-dokumentation-skill`, `general-hpc-connection-skill`, `sc-create-biologic-website` (website tab).

### Project 578 worked example (GSE136831 + GSE128033 vs GSE135893, full object)

Set-up facts (read from the object, 2026-11-28): 279,738 cells, 79 samples; fibroblast lineage (clusterName Fibroblast, Myofibroblast) 9,674 cells, of which 6,560 in the discovery datasets (GSE136831 3,675; GSE128033 2,885; 42 of 56 samples with >= 10 cells) and 3,114 in GSE135893; reference states in GSE135893: HAS1 High 146 cells from one IPF sample (TILD001_IPF), PLIN2+ 1,139 cells from 11 samples (4 with >= 10 cells), Fibroblasts 265, Myofibroblasts 929; analyst decisions of 2026-11-28 (in-object reference, full object, everything including Tensor-cell2cell) are in `reference/decision_log.md`.

Final results (full object, 279,738 cells; all numbers read back from `workdir/analysis_V2/has1_plin2/full/`; analyst gate decision per state: PLIN2 discrete, HAS1 programme):

| item | value |
|---|---|
| data | 58 samples in the two discovery datasets, 56 with fibroblast-lineage cells (6,560 cells); the GSE135893 cells of the object are the held-out reference; the new column `cta_celltypes_including_HAS1_and_PLIN2_Fibs` has HAS1prog_high_Fibroblast 656 cells (25 Control / 631 IPF) and PLIN2pos_Fibroblast 166 (79 / 87) |
| reference signatures | PLIN2+ from paired sample pseudobulks; HAS1 High single-donor fallback (146 cells, one sample TILD001_IPF) |
| detection / ambient audit | defining marker detected in 16.05 % (HAS1) and 39.68 % (PLIN2) of discovery lineage cells; PLIN2 audited against ambient RNA (decontX counts) |
| subclustering | subcluster-enriched cells: HAS1 1,091, PLIN2 2,317 (one line of evidence) |
| null scores and positive control | cells above the detection-matched null (q < 0.05): HAS1 569 (8.67 %), PLIN2 2,351 (35.84 %); the positive control (LIMCH1 lipofibroblast set) reached 21.1 % |
| transfer and LODO | CellTypist label p >= 0.5: HAS1 1,587 cells (all GSE136831), PLIN2 182; leave-one-donor-out recall HAS1 0.0 (one test donor), PLIN2 0.978 (9 test donors, precision 0.849) |
| consensus and gate decision | PLIN2 consensus 166 cells, 25 patients, both datasets -> discrete; HAS1 discrete consensus 269 cells, all GSE136831, LODO recall 0 -> programme (top decile, 656 cells) |
| characterisation | abundance GLMM HAS1 programme IPF vs Control log-OR 2.34 (padj 2.3e-5); PLIN2+ within lineage log-OR -0.21 (p 0.66), share of all cells log-OR +1.34 (padj 0.007); DE vs other fibroblasts: HAS1 state 2,052 genes (13 vs 13 patients; ADAM12, CTHRC1, ENPP1, FN1, TGFBI; EMT ORA padj 6.6e-27; PROGENy TGFb 10.35), PLIN2+ state 258 genes (5 vs 5, provisional; C3, CFD, C7, MT genes, SFRP1; NFkB 3.49, STAT3 3.77, NR1H3 5.28, TGFb -4.87) |
| CCC and chains | Tensor-cell2cell rank 4: Factor 3 IPF-associated (patient padj 0.019), HAS1 state sender rank 2 of 31; chains: collagen -> integrin / SDC1 / CD44 / DDR strongest; PDGF, WNT, IL13, FGF7/10 no passing hops (hypotheses) |

Limitations (provisional results): the reference HAS1-high state comes from one donor (LODO recall 0); the HAS1 label is a programme state, not a discrete cell type; the new states have >= 5 cells in only 15 (HAS1 programme) and 9 (PLIN2+) of 58 samples, so the tensor and the chains are provisional; PLIN2 DE rests on 5 vs 5 patients; IPF vs Control DE within the new states and the DE-based CCC for them are not testable (HAS1 12 vs 1, PLIN2 3 vs 2 pseudobulks).

Bugs fixed during the port to project 578 (check these first when adapting the module):

1. YAML null key: a key in the YAML (design / params) was parsed as null; quote keys that YAML reads as null.
2. scANVI runs in a clean subprocess: libR is loaded with RTLD_GLOBAL in the kernel process once R is used, which conflicts with the scANVI (torch) libraries.
3. `groupby(..., observed=True)` on categorical obs columns (empty category combinations otherwise).
4. F-prefix subcluster label mismatch: the subcluster labels carried an `F` prefix that did not match the labels of the enrichment table, which zeroed evidence line c1; normalise labels once.
5. `decision_gate` keyword argument: the call and the function signature were out of step; fixed.
6. Per-state gate decision: `gate.decision` may be a mapping `{PLIN2: discrete, HAS1: programme}`; chapter 05, the key framing text and the process map handle both a single string and a per-state mapping (the map station reads 'Gate: PLIN2+ discrete / HAS1 programme').
7. Sample counts: 58 samples in the discovery datasets, 56 with fibroblast-lineage cells; texts must say which one is meant.

### Project 632 worked example (prior example; GSE286182 single-nucleus, geosketch pilot, 2026-11-24/25)

| item | value |
|---|---|
| data | geosketch 50,000 of 488,392 nuclei; 6,443 fibroblast nuclei (Alveolar 5,779, Adventitial 271, Airway 220, Fibrotic 173), 19 subjects, 54 cores; mural outgroup 1,613 |
| reference | GSE135893 (downloaded from GEO there): HAS1 High 179 cells / 1 donor (TILD001); PLIN2+ 1,287 cells / 18 donors (5 with >= 10 cells; TILD001 64 %) |
| reference genes | HAS1-high 49 up consensus (stress / senescence-like: SERPINB2, CDKN2A, HSPD1, DUSP4, PTHLH); PLIN2+ 227 up / 109 down; HAS1 detected in 82 % of TILD001 PLIN2+ cells |
| detection in nuclei | HAS1 0.05 %, PLIN2 3.4 % (ambient ratio 3.6), PPARG ambient (ratio 16.7, MacAlveolar), FABP4 0.7 %, ADIPOQ 0.05 %, CIDEC 0.03 %; 379 of 1,074 candidates >= 5 % |
| signatures | HAS1hi_sn +15 / -15 (5 consensus + 10 support; negative all support tier), PLIN2fib_sn +25 / -30 |
| subclustering | 13 subclusters at r = 1.0; no HAS1 / PLIN2 subcluster at any of 9 resolutions; Fibrotic F11 TGFb ULM 5.89 |
| null scores | 0 nuclei q < 0.05 for both sets (p <= 0.01: 0.40 % and 0.71 %); LIMCH1 positive control 43 % |
| transfer | fibroblast-only CellTypist: Myofibroblasts 6,409, Fibroblasts 31, PLIN2+ 3, HAS1 High 0; scANVI 100 % Myofibroblasts; LODO recall HAS1 High 0.00, PLIN2+ 0.94 (0.86 without TILD001) |
| consensus | 0 / 0 (0 nuclei with >= 2 lines) |
| decision | analyst 2026-11-25: option B as labels -> `HAS1prog_high_Fibroblast` (#D2B4E1, Fibrotic family), `PLIN2prog_high_Fibroblast` (#0069E1, Adventitial family); 645 nuclei per top decile before overlap assignment |
| characterisation | HAS1prog: TGF-beta / ECM (EMT NES 2.37, PROGENy TGFb 7.5), IPF GLMM log-OR 0.65 (p 0.023, BH 0.15), fibrosis score p 0.003 (BH 0.08). PLIN2prog: adventitial NF-kB / complement (NFkB 5.0, TNFa 4.3), no IPF difference; lipid / PPARG and IL-4 / IL-13 expectations not supported |
| CCC | LIANA+ 1.10 (consensus resource + flagged custom HAS1/HAS3 -> CD44/HMMR pairs; expr_prop 0.1): only ECM -> adhesion and IGF1 -> IGF1R testable; HA-synthase, TGFB, PDGF, WNT/RSPO, IL13/IL4, CXCL12/14 and lipid axes below nucleus detection. DE-based CCC (edgeR QL for the fibroblast levels, calibrated vs glmGamPoi Spearman 0.998): HAS1prog sender 305 up / 104 down, PLIN2prog 275 / 23; programme-specific senders 187 / 157. Tensor-cell2cell (54 cores x 25 cell types, rank 6): factor 1 = IPF ECM programme (patient padj 0.0023, rho 0.71 with fibrosis score), HAS1prog top sender but remaining alveolar fibroblasts load equally. Chains: 383,849 pass, none BH-significant; HAS1prog relays most consistent (per-core delta +0.5-0.6, 54-67 % IPF vs 0-10 % Control cores). Caches: liana_by_sample.csv.gz (587 MB, 25 min), tensor_object.pkl + tensor_factors.pkl (about 3 h) - never recompute in a re-run |

## Maintenance

Review when the reference dataset, the project object or the LIANA resource changes; fill the project 578 worked example after the full-object run.
Staleness signals: the demo fails, the gate thresholds in `params.yaml` differ from the design file section `has1_plin2` or the notebooks, or the book check fails.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Habermann AC et al. Sci Adv 2020, doi:10.1126/sciadv.aba1972 (GSE135893; HAS1-high, PLIN2+ fibroblasts).
- Adams TS et al. Sci Adv 2020, doi:10.1126/sciadv.aba1983 (GSE136831).
- Morse C et al. Eur Respir J 2019, doi:10.1183/13993003.02441-2018 (GSE128033).
- Adams, Schupp et al. bioRxiv 2025, doi:10.1101/2025.06.10.658504 (GSE286182, prior example).
- Sharma G, Wu W, Dalal EN. Color Res Appl 2005 (CIEDE2000).
- Dominguez Conde C et al. Science 2022 (CellTypist); Xu C et al. Mol Syst Biol 2021 (scANVI); Dimitrov D et al. Nat Cell Biol 2024 (LIANA+); Badia-i-Mompel P et al. Bioinf Adv 2022 (decoupler).
- Single-cell best-practices guide: https://www.sc-best-practices.org/
- Full literature list: `reference/HAS1_PLIN2_literature_references.csv`.
