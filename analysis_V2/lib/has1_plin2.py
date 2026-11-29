"""has1_plin2.py - shared constants and helpers of the book 05_has1_plin2_fibroblasts (skill sc-HAS1-PLIN2-fib-deep-research).

Imported by the chapters after `from ipf578 import *`:  from has1_plin2 import *
All parameters come from the design file section has1_plin2 (design/IPF578.design.yaml), which mirrors the skill's params.yaml.
"""
import hashlib, json, os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd

GATE_OK = ("discrete", "programme", "none")


def hp_consts(design, v2work):
    """names of columns / cell types / paths used by every chapter (read from design['has1_plin2'])"""
    H = design["has1_plin2"]; S, R, C = H["scope"], H["reference"], H["covariates"]
    return SimpleNamespace(
        H=H, FIB=list(S["lineage_types"]), OUTG=list(S["outgroup_types"]), DISC=list(S["discovery_datasets"]), VALID=S["validation_dataset"],
        DS=S["dataset_col"], GRP=C["group"], SMP=C["sample"], PAT=R["patient_col"], REFCOL=R["celltype_col"], STATES=list(R["states"]),
        AMB=list(H["audit"]["ambient_sources"]), COL=H["annotation"]["column"], LATENT=H["identification"]["latent"],
        WORK=Path(v2work) / "has1_plin2", DET=float(H["audit"]["det_threshold"]), GATE=gate_decision(design, required=False), GATE_STATES=gate_states(design, required=False))


STATES = ("HAS1", "PLIN2")


def gate_states(design, required=True):
    """per-state gate decision {'HAS1': mode, 'PLIN2': mode}, mode in discrete | programme | none.
    The design entry has1_plin2.gate.decision is either a single string (applies to both states; backwards compatible)
    or a mapping {PLIN2: discrete, HAS1: programme}. Returns None while it is not recorded (required=False)."""
    d = design["has1_plin2"]["gate"].get("decision")
    if isinstance(d, str):
        d = {k: d for k in STATES}
    ok = isinstance(d, dict) and set(d) == set(STATES) and all(v in GATE_OK for v in d.values())
    if ok and "none" in d.values() and set(d.values()) != {"none"}:
        raise RuntimeError(f"has1_plin2.gate.decision {d}: 'none' for one state only is not supported; record a mode for both states or 'none' for both")
    if not ok:
        if required:
            raise RuntimeError(f"STOP: has1_plin2.gate.decision in design/IPF578.design.yaml is {d!r}; the analyst must record one of {GATE_OK} (one string, or a mapping "
                               f"for {STATES}) after the chapter-04 decision brief before the annotation chapter writes anything.")
        return None
    return {k: d[k] for k in STATES}


def gate_decision(design, required=True):
    """summary of the gate decision: 'discrete' | 'programme' | 'none' when both states share it, 'mixed' when they differ (per-state, see gate_states); None if not recorded"""
    st = gate_states(design, required)
    if st is None:
        return None
    v = set(st.values())
    return v.pop() if len(v) == 1 else "mixed"


def level_specs(design):
    """per state: dict(mode, level, spec) with the level name / colour-anchor spec of the design file annotation.levels for the decided mode"""
    st = gate_states(design, required=True); LV = design["has1_plin2"]["annotation"]["levels"]; out = {}
    for k, mode in st.items():
        if mode == "none":
            continue
        name = next(n for n in LV[mode] if n.startswith(k))
        out[k] = dict(mode=mode, level=name, **LV[mode][name])
    return out


def level_names(design):
    """{'HAS1': <level name>, 'PLIN2': <level name>} of the new annotation levels according to the per-state gate decision"""
    return {k: v["level"] for k, v in level_specs(design).items()}


def key_framing(design):
    """key-framing callout (markdown) shown at the top of every chapter and on the main page; follows the (per-state) gate decision in the design file"""
    H = design["has1_plin2"]; g = H["gate"]; st = gate_states(design, required=False); col = H["annotation"]["column"]
    base = ("The question of this book: can the **HAS1-high** and **PLIN2+ fibroblasts** of Habermann et al. (Sci Adv 2020; GSE135893) be identified in the "
            "fibroblast lineage (`Fibroblast`, `Myofibroblast`) of the two other cohorts of the integrated object, **GSE136831 and GSE128033** (whole-cell scRNA-seq)? "
            "The reference states are the GSE135893 cells inside the object (author labels), the GSE135893 cells are the held-out validation set, and all chapters use the **full object**.")
    who = f"Decision ({g.get('date')}, {g.get('decided_by')})"; note = (f" {g.get('note')}" if g.get("note") else "")
    if st is None:
        txt = (base + " **Status: the analyst gate decision (discrete state / programme state / not resolvable) is not recorded yet** "
               f"(design file `has1_plin2.gate.decision`); the annotation column `{col}` does not exist until it is. Results of chapters 00b-04 are the evidence for the decision.")
    elif set(st.values()) == {"none"}:
        txt = base + f" **{who}: not resolvable.** No annotation column was written; the scores remain evidence only." + note
    else:
        ln = level_names(design)
        desc = {"discrete": lambda k: f"**{k}: discrete state** - the consensus cells of all three evidence lines of chapter 04 are annotated as `{ln[k]}`",
                "programme": lambda k: f"**{k}: programme state** - the top decile (within the discovery lineage) of the detection-aware reference-programme score is annotated as `{ln[k]}`; "
                                       "a score-defined programme, not the published cell type"}
        parts = [desc[st[k]](k) for k in ("PLIN2", "HAS1")]
        head = f"**{who}: " + ("per-state (mixed).**" if len(set(st.values())) > 1 else f"{st['HAS1']} states.**")
        txt = base + f" {head} " + "; ".join(parts) + f". Both are levels of `{col}`; a cell that qualifies for both is labelled with the discrete state." + note
    return f'\n::: {{.callout-important title="Key framing"}}\n{txt}\n:::\n'


def md5sum(p, bs=1 << 24):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(bs), b""):
            h.update(chunk)
    return h.hexdigest()


def age_numeric(s):
    """meta_Age is stored as a category of strings ('22.0'); NaN where missing"""
    return pd.to_numeric(pd.Series(s).astype(str), errors="coerce")


def add_cta_colors(adata, col, palette):
    """<col>_color per cell and uns['<col>_colors'] in category order (house convention for cta_ columns)"""
    cats = list(adata.obs[col].cat.categories)
    missing = [c for c in cats if c not in palette]
    if missing:
        raise KeyError(f"no colour for {missing}")
    adata.obs[f"{col}_color"] = adata.obs[col].astype(str).map(palette).values
    adata.uns[f"{col}_colors"] = [palette[c] for c in cats]


def lineage_masks(obs, K):
    """boolean arrays over obs: discovery lineage ('target'), validation-dataset lineage, mural outgroup of the discovery datasets"""
    ct = obs["clusterName"].astype(str).values; ds = obs[K.DS].astype(str).values
    disc = np.isin(ds, K.DISC)
    return dict(target=disc & np.isin(ct, K.FIB), valid=(ds == K.VALID) & (np.isin(ct, K.FIB) | obs[K.REFCOL].isin(K.STATES).values), outgroup=disc & np.isin(ct, K.OUTG), disc=disc)
