"""Process-map spec - project 578 IPF integration, analysis V2 (skill general-nf-metro-dokumentation-skill).
Single source of truth for the tube map in chapter 00. The integration decision is read from
workdir/analysis_V2/integration_choice.json (written by chapter 06), so the map follows the benchmark result.
Single-cell data: Piccadilly-line blue (single-nuclei would be Central-line red)."""
import json
from pathlib import Path

def _root():
    p = Path(__file__).resolve()
    for q in p.parents:
        if (q / ".project_structure.json").exists(): return q
    raise FileNotFoundError(".project_structure.json")
_choice_f = _root() / "workdir" / "analysis_V2" / "integration_choice.json"
CHOICE = json.loads(_choice_f.read_text()) if _choice_f.exists() else {"method": "pending", "rule": "benchmark not yet run"}
METHODS = {"unintegrated": "Unintegrated PCA", "harmony": "Harmony", "bbknn": "BBKNN", "scVI": "scVI", "scANVI": "scANVI"}
SEL = CHOICE["method"]
CCV = CHOICE.get("cc_variant", "pending")
CCN = {"none": "No cell-cycle regression", "partial": "Partial CC regression (S-G2M)", "full": "Full CC regression (S, G2M)"}

SC_COLOUR = "#003688"           # London Piccadilly line (single-cell RNA-seq)
SN_COLOUR = SC_COLOUR           # name used by the build script
TITLE = "Project 578 - IPF scRNA-seq re-analysis V2: process map"
LINES = [("sn", "Single-cell RNA-seq (selected path)", SC_COLOUR, None),
         ("alt", "Option tested, not used", SC_COLOUR, "dotted")]
FILES = [("files", "sn_in", "GEO", "GSE136831, GSE135893, GSE128033"),
         ("file", "sn_out", "h5ad", "IPF578_full / IPF578_geosketch")]

_int_main = [("isel", METHODS.get(SEL, f"Selected: {SEL}"))]
_int_spurs = [(f"i_{k}", v, "alt") for k, v in METHODS.items() if k != SEL][:4]

REGIONS = [
    dict(id="imp", title="Data import", line="sn",
         main=[("sn_in", ""), ("load", "Load count matrices"), ("call", "emptyDrops cell calling"), ("meta", "GEO patient metadata")],
         decisions=[dict(step="Input", selected="GEO count matrices", tested="legacy merged object (IPF.h5ad)",
                         basis="analyst decision 2026-11-20: rebuild from counts"),
                    dict(step="Samples", selected="79 Control/IPF samples", tested="legacy 97 (incl. 18 COPD labelled IPF)",
                         basis="COPD samples mislabelled in legacy design; excluded")]),
    dict(id="qc", title="Quality control", line="sn",
         main=[("filt", "Fixed QC cut-offs"), ("amb", "DecontX ambient RNA"), ("dbl", "scDblFinder doublets")],
         spurs={"meta": [("mad", "MAD filtering", "alt")], "filt": [("soupx", "SoupX GSE128033 only", "alt")]},
         decisions=[dict(step="Cell filtering", selected="legacy fixed cut-offs", tested="5-MAD outliers (reported only)",
                         basis="continuity with legacy analysis"),
                    dict(step="Ambient RNA", selected="DecontX, all datasets", tested="SoupX/CellBender (GSE128033 only)",
                         basis="two datasets lack empty droplets; one method for all")]),
    dict(id="norm", title="Normalisation and integration", line="sn",
         main=[("norm", "Shifted log normalisation"), ("hvg", "Batch-aware HVG (3,000)"), ("sketch", "Geosketch 50,000 cells"),
               ("ccsel", CCN.get(CCV, "Cell-cycle variant pending"))] + _int_main,
         spurs={"sketch": [(f"cc_{k}", v, "alt") for k, v in CCN.items() if k != CCV], "ccsel": _int_spurs},
         decisions=[dict(step="Cell-cycle regression", selected=CCN.get(CCV, CCV), tested=", ".join(v for k, v in CCN.items() if k != CCV),
                         basis=CHOICE.get("cc_rule", "")),
                    dict(step="Integration", selected=METHODS.get(SEL, SEL), tested=", ".join(v for k, v in METHODS.items() if k != SEL),
                         basis=f"scib-metrics benchmark: {CHOICE.get('rule', '')}")]),
    dict(id="cl", title="Clustering and annotation", line="sn",
         main=[("clust", "Leiden clustering"), ("anno", "scANVI label transfer"), ("ct", "CellTypist HLCA check"), ("sn_out", "")],
         spurs={"clust": [("manual", "Manual marker annotation", "alt")]},
         decisions=[dict(step="Cell types", selected="scANVI transfer of harmonised author labels", tested="manual marker annotation",
                         basis="analyst decision: comparability with legacy DGE")]),
    dict(id="dge", title="Differential expression", line="sn",
         main=[("pb", "Pseudobulk per sample"), ("glm", "glmGamPoi IPF vs Control"), ("enr", "ORA and fgsea")],
         decisions=[dict(step="DGE", selected="glmGamPoi pseudobulk, ~ diagnosis + dataset", tested="",
                         basis="analyst decision (accuracy)")]),
    dict(id="ccc", title="Cell-cell communication", line="sn",
         main=[("lr", "LIANA consensus per condition"), ("dlr", "DE-based differential CCC"), ("tc2c", "Tensor-cell2cell across samples")],
         decisions=[dict(step="CCC", selected="LIANA rank_aggregate + glmGamPoi-based LR statistics + Tensor-cell2cell", tested="",
                         basis="analyst decision (user request: IPF vs Control communication changes)")]),
    dict(id="da", title="Differential abundance", line="sn",
         main=[("prop", "Proportions: sccomp, propeller, scCODA"), ("milo", "Milo neighbourhood DA")],
         decisions=[dict(step="Composition", selected="sccomp (primary) + propeller + scCODA concordance; Milo on the integrated graph",
                         tested="", basis="template analysis 690 modules 06 and 10")]),
    dict(id="mofa", title="Multicellular factor analysis", line="sn",
         main=[("mcov", "Sample covariates"), ("mfit", "MOFAcell model"), ("mint", "Factor interpretation")],
         decisions=[dict(step="MOFAcell", selected="cell-type views + composition view, ARD, seed stability", tested="",
                         basis="template analysis 690 module 12")]),
]
LINKS = [("meta", "filt", "sn"), ("dbl", "norm", "sn"), ("isel", "clust", "sn"), ("sn_out", "pb", "sn"), ("glm", "lr", "sn"), ("sn_out", "prop", "sn"), ("sn_out", "mcov", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
