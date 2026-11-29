"""Process-map spec - project 578 IPF integration, analysis V2, book 05_has1_plin2_fibroblasts (skill general-nf-metro-dokumentation-skill).
Single source of truth for the HAS1 / PLIN2 fibroblast tube map (chapter 00). Whole-cell scRNA-seq: Piccadilly-line blue. The gate decision is read from the design file
(has1_plin2.gate) so the map follows the analyst decision; until it is recorded the gate station shows 'pending'."""
import yaml
from pathlib import Path

def _root():
    p = Path(__file__).resolve()
    for q in p.parents:
        if (q / ".project_structure.json").exists(): return q
    raise FileNotFoundError(".project_structure.json")
_d = yaml.safe_load((_root() / "scripts" / "IPF_integration" / "design" / "IPF578.design.yaml").read_text())
_g = (_d.get("has1_plin2", {}).get("gate", {}) or {}).get("decision") or "pending"
# decision = one string (discrete | programme | none | pending) or a per-state mapping {PLIN2: discrete, HAS1: programme}
_STATE_LABEL = {"PLIN2": "PLIN2+", "HAS1": "HAS1-high"}
_KIND_TXT = {"discrete": "discrete state", "programme": "programme state (top decile)", "none": "not resolvable, no new level"}
if isinstance(_g, dict):
    GATE = "mixed" if len(set(_g.values())) > 1 else next(iter(_g.values()))
    _per = {k: v for k, v in _g.items() if v}
    _st = " / ".join("%s %s" % ((_STATE_LABEL.get(k, k) if v == "discrete" else k), v) for k, v in _per.items()) if _per else "pending"
    GATE_STATION = "Gate: " + _st                      # e.g. 'Gate: PLIN2+ discrete / HAS1 programme'
    GATE_MIXED_TXT = "analyst decision per state: " + "; ".join("%s %s" % (_STATE_LABEL.get(k, k), _KIND_TXT.get(v, v)) for k, v in _per.items())
else:
    GATE = _g
    GATE_STATION = "Decision gate" if GATE == "pending" else "Gate: " + GATE
    GATE_MIXED_TXT = ""
GATE_TXT = {"pending": "decision pending (analyst gate)", "discrete": "analyst decision: discrete states", "programme": "analyst decision: programme states (top decile within the lineage)", "none": "analyst decision: not resolvable, no new level", "mixed": GATE_MIXED_TXT}[GATE]
SC_COLOUR = "#003688"           # London Piccadilly line (single-cell RNA-seq)
SN_COLOUR = SC_COLOUR           # name used by the build script
TITLE = "Project 578 - IPF scRNA-seq re-analysis V2: HAS1 / PLIN2 fibroblasts (full object)"
LINES = [("sn", "Single-cell RNA-seq (selected path)", SC_COLOUR, None),
         ("alt", "Option considered, not used", SC_COLOUR, "dotted")]
FILES = [("file", "sn_in", "h5ad", "IPF578 full object"),
         ("file", "sn_out", "csv", "Labels, tables, CCC chains")]
REGIONS = [
    dict(id="sig", title="Literature and signatures", line="sn",
         main=[("sn_in", ""), ("lit", "Literature"), ("ref", "GSE135893 ref DE"), ("aud", "Detection audit"), ("nsig", "Detection-aware")],
         spurs={"aud": [("tabonly", "Table-only sets", "alt")]},
         decisions=[dict(step="Reference", selected="the GSE135893 cells inside the object (cta_author_GSE135893, counts layer): PLIN2+ paired sample pseudobulk edgeR QL; HAS1-high single donor (edgeR vs donor range + within-donor Wilcoxon)",
                         tested="user marker table only; GEO download", basis="analyst decision 2026-11-28; HAS1 High = 146 cells from 1 sample (TILD001_IPF)"),
                    dict(step="Signature genes", selected="consensus genes detected in >= 5 % of discovery fibroblast-lineage cells, decontX retained >= 0.6, ambient ratio <= 1.5, 15-30 genes per direction",
                         tested="table-only sets (all user markers)", basis="detection and ambient audit of chapter 02 (GSE136831, GSE128033)")]),
    dict(id="idn", title="Identification", line="sn",
         main=[("subc", "Fib subclusters"), ("nullz", "Null-z scores"), ("fxfer", "Fib transfer"), ("cons", "Consensus")],
         spurs={"nullz": [("ctlung", "CellTypist lung", "alt"), ("scanvi", "scANVI surgery", "alt")]},
         decisions=[dict(step="Subclustering", selected="lineage-only kNN on X_scANVI_none (discovery cells), Leiden sweep 0.2-1.5, finest resolution <= 1.0 with every subcluster >= 30 cells and >= 3 patients",
                         tested="9 resolutions", basis="rule of the skill; dataset and patient composition checked per subcluster"),
                    dict(step="Scores", selected="per-cell z against 1,000 detection-matched random sets, BH over cells", tested="AUCell, mean-centred scores", basis="positive control (LIMCH1 lipofibroblast set) shows whether the test has power"),
                    dict(step="Transfer", selected="CellTypist lineage-only model (GSE135893 fibroblast states, detected genes), leave-one-donor-out on the reference donors",
                         tested="CellTypist whole-lung model (book 01); scANVI/scArches surgery (cross-check only)", basis="cross-dataset shift: the held-out reference donors show whether a state is predictable"),
                    dict(step="Consensus", selected="subcluster enriched AND cell q < 0.05 AND transfer p >= 0.5", tested=">= 2 of 3 lines", basis="chapter 04 decision brief")]),
    dict(id="ann", title="Decision gate and annotation", line="sn",
         main=[("gate", GATE_STATION), ("lab", "New levels"), ("cta", "cta_ column")],
         spurs={"gate": [("disc", "Discrete labels", "alt"), ("prog", "Programme labels", "alt"), ("sconly", "Scores only", "alt")]},
         decisions=[dict(step="Gate", selected=GATE_TXT, tested="A discrete HAS1high / PLIN2pos levels; B top-decile programme states; C scores only", basis="analyst decision on the chapter-04 brief, recorded in the design file (has1_plin2.gate)"),
                    dict(step="Colours", selected="CIEDE2000 family shades computed in chapter 05", tested="Crick palette fallback", basis="dE00 >= 15 to every palette colour, >= 25 between the two new colours")]),
    dict(id="chr", title="Characterisation", line="sn",
         main=[("abund", "Abundance GLMM"), ("corr", "Correlates"), ("pbde", "Pseudobulk DGE"), ("dcp", "Pathways")],
         spurs={"corr": [("ggp", "glmGamPoi", "alt")]},
         decisions=[dict(step="Abundance", selected="binomial GLMM cbind(k, n-k) ~ group + dataset + (1|sample), logit LM, per-patient Wilcoxon", tested="sample-level tests only", basis="58 samples (56 with fibroblast-lineage cells), dataset partly confounded with diagnosis"),
                    dict(step="DGE", selected="edgeR QL on patient x state pseudobulks (>= 10 cells), design ~ group + dataset, decontX sensitivity", tested="glmGamPoi (book 02)", basis="paired and dataset-adjusted designs; compared with book 02 in chapter 07")]),
    dict(id="ccc", title="Cell-cell communication", line="sn",
         main=[("liana", "LIANA consensus"), ("deccc", "DE-based CCC"), ("tensor", "Tensor-c2c"), ("chains", "Multi-hop chains"), ("sn_out", "")],
         spurs={},
         decisions=[dict(step="CCC", selected="LIANA+ rank_aggregate per condition; DE-based CCC on patient-level pseudobulk statistics; Tensor-cell2cell on per-sample scores; multi-hop chains A->X->B through the new states (hypotheses)",
                         tested="", basis="everything including Tensor-cell2cell (analyst decision 2026-11-28); all intermediates cached")]),
]
LINKS = [("nsig", "subc", "sn"), ("cons", "gate", "sn"), ("cta", "abund", "sn"), ("dcp", "liana", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
