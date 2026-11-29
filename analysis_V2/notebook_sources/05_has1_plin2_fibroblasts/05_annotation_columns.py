# title: Annotation and colour columns for the HAS1 / PLIN2 states
# %% [markdown]
# # Annotation and colour columns: HAS1-high and PLIN2+ fibroblast states
#
# **This chapter writes to the project object and runs only after the analyst gate.** The first cell reads `has1_plin2.gate.decision` from the design file (`design/IPF578.design.yaml`) and **stops** unless it is
# one of `discrete`, `programme`, `none` (the decision is taken on the chapter-04 decision brief). The new obs column `cta_celltypes_including_HAS1_and_PLIN2_Fibs` is `clusterName` with new levels inserted after the last fibroblast-lineage level:
#
# | decision | new levels | rule |
# |---|---|---|
# | `discrete` | `HAS1high_Fibroblast`, `PLIN2pos_Fibroblast` | discovery cells with the consensus call (all three evidence lines of chapter 04); cells called for both states stay unchanged |
# | `programme` | `HAS1prog_high_Fibroblast`, `PLIN2prog_high_Fibroblast` | discovery fibroblast-lineage cells in the top decile of the detection-aware reference-programme null z (`HAS1hi_sig`, `PLIN2fib_sig`) within the lineage; cells in both deciles go to the programme with the higher within-lineage percentile rank (ties: HAS1) |
# | per state (`decision: {PLIN2: discrete, HAS1: programme}`) | one level per state, each by its own rule above | **mixed decision (2026-11-28): `PLIN2pos_Fibroblast` = discrete consensus cells; `HAS1prog_high_Fibroblast` = top decile of the HAS1 null z. A cell qualifying for both is labelled with the discrete level (count reported)** |
# | `none` | none | nothing is written; the chapter only records the decision |
#
# Cells of GSE135893 (the reference dataset) and all cells outside the discovery fibroblast lineage keep their `clusterName`. Columns written: `cta_celltypes_including_HAS1_and_PLIN2_Fibs` (+ `_color`, `uns[..._colors]` in category order),
# `HAS1prog_score_nullz`, `PLIN2prog_score_nullz` (NaN outside the discovery lineage), `HAS1prog_top_decile`, `PLIN2prog_top_decile`, `HAS1high_consensus`, `PLIN2pos_consensus` (bool). A safety copy of the object is made first (md5-verified);
# the save uses the house helper `save_latest` (atomic, `.md5`, manifest row). New colours: shades of the lineage families chosen by CIEDE2000 distance (>= 15 to every palette colour, >= 25 between the two new colours), computed here for project 578.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Keep the original annotation untouched and add refined labels as a new column; name score-defined groups by the programme that defines them.
# - New category colours must be perceptually distinct (CIEDE2000) from all colours already in the palette.
#
# Further reading: [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = False   # full object (analyst decision 2026-11-28)
design, samples = setup_chapter("05_annotation_columns.ipynb")
from has1_plin2 import *
K = hp_consts(design, V2WORK); show(key_framing(design)); show(rn_tables_init())
GATE = gate_decision(design, required=True)          # STOPS here unless the analyst has recorded discrete | programme | none (one string or a per-state mapping)
ST = gate_states(design, required=True)               # {"HAS1": mode, "PLIN2": mode}
WRITE = GATE != "none"
print(f"gate decision recorded in the design file: {GATE} {ST} ({design['has1_plin2']['gate'].get('date')}, {design['has1_plin2']['gate'].get('decided_by')}); write the object: {WRITE}")
if not WRITE: show("**Decision `none`: no annotation column is written; the following cells are skipped.**")
import time, json, shutil, hashlib, itertools, warnings, sys
import anndata as ad, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "sc-HAS1-PLIN2-fib-deep-research" / "scripts")); import rare_state_core as rsc
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
BASE = K.WORK / ("geosketch" if use_gs else "full"); OUT = BASE / "identification"
BACKUP = K.WORK / "backup" / f"IPF578_{'geosketch' if use_gs else 'full'}.pre_has1_plin2.h5ad"
NB = "05_has1_plin2_fibroblasts/05_annotation_columns.ipynb"; SECTION = "05hp_annotation_columns"
COL = K.COL; FIB = K.FIB; AN = K.H["annotation"]; CP = AN["colours"]
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
NEWCOLS = [COL, f"{COL}_color", "HAS1prog_score_nullz", "PLIN2prog_score_nullz", "HAS1prog_top_decile", "PLIN2prog_top_decile", "HAS1high_consensus", "PLIN2pos_consensus"]
if WRITE:
    LS = level_specs(design); NEW = {k: dict(level=LS[k]["level"], anchor=LS[k]["anchor"], hue_win=LS[k]["hue_window"], mode=LS[k]["mode"]) for k in ("HAS1", "PLIN2")}
    print(f"object: {OBJ}  | backup: {BACKUP}\nnew levels: {[v['level'] for v in NEW.values()]}")

# %% [markdown]
# ## Safety copy of the project object
# The object is copied to `workdir/analysis_V2/has1_plin2/backup/` (with md5) before anything is written. On a re-run the existing copy is kept if its md5 verifies
# (the copy always holds the state *before* this module wrote its columns).

# %%
if WRITE:
    md5_obj = md5sum(OBJ); md5_rec = Path(str(OBJ) + ".md5").read_text().split()[0]
    assert md5_obj == md5_rec, "project object md5 does not match its .md5 file"
    BACKUP.parent.mkdir(parents=True, exist_ok=True)
    if BACKUP.exists() and Path(str(BACKUP) + ".md5").exists() and md5sum(BACKUP) == Path(str(BACKUP) + ".md5").read_text().split()[0]:
        print(f"backup exists and verifies: {BACKUP.name} md5 {Path(str(BACKUP) + '.md5').read_text().split()[0]} (kept)")
    else:
        tmp = BACKUP.with_suffix(".h5ad.tmp"); shutil.copy2(OBJ, tmp)
        m = md5sum(tmp); assert m == md5_obj, "backup copy md5 differs from source"
        os.replace(tmp, BACKUP); Path(str(BACKUP) + ".md5").write_text(f"{m}  {BACKUP.name}\n")
        print(f"backup written: {BACKUP} md5 {m}")
    print(f"project object before this chapter: md5 {md5_obj}")

# %% [markdown]
# ## Labels
# Inputs: chapter-04 candidate-call table (`HAS1_PLIN2_candidate_calls.csv.gz`, one row per discovery fibroblast-lineage cell, keyed by `cell_id` = `obs_names`).

# %%
if WRITE:
    A = ad.read_h5ad(OBJ)
    for c in NEWCOLS:
        if c in A.obs: del A.obs[c]                                   # idempotent re-run
    A.uns.pop(f"{COL}_colors", None)
    CAND = pd.read_csv(OUT / "HAS1_PLIN2_candidate_calls.csv.gz", index_col="cell_id")
    is_t = lineage_masks(A.obs, K)["target"]; t_ids = A.obs_names[is_t]
    assert CAND.index.is_unique and set(CAND.index) == set(t_ids), "candidate table cell_ids != discovery fibroblast-lineage obs_names"
    assert (CAND.clusterName.reindex(t_ids).values == A.obs.clusterName[is_t].astype(str).values).all()
    C = CAND.reindex(t_ids)
    SIGN = {"HAS1": "HAS1hi_sig", "PLIN2": "PLIN2fib_sig"}
    pr = {k: C[f"{v}_nullz"].rank(pct=True) for k, v in SIGN.items()}
    # per-state flag: discrete state -> consensus call of all three evidence lines; programme state -> top decile of the null z within the discovery lineage
    flag = {k: (C[f"{k}_consensus"] if ST[k] == "discrete" else C[f"{k}_topdecile"]).astype(bool) for k in SIGN}
    lab = pd.Series(np.nan, index=C.index, dtype=object)
    both = flag["HAS1"] & flag["PLIN2"]
    for k in SIGN: lab[flag[k] & ~both] = NEW[k]["level"]
    if ST["HAS1"] != ST["PLIN2"]:                                            # overlap rule: the discrete state wins
        dk = next(k for k in SIGN if ST[k] == "discrete"); win = {k: both if k == dk else both & False for k in SIGN}
        for k in SIGN: lab[win[k]] = NEW[k]["level"]
        TIE = dict(n_both=int(both.sum()), n_to_discrete_level=int(both.sum()), discrete_level=NEW[dk]["level"], rule="a cell qualifying for both states is labelled with the discrete state (PLIN2pos_Fibroblast)")
    elif GATE == "programme":
        to_h = both & (pr["HAS1"] >= pr["PLIN2"]); to_p = both & (pr["HAS1"] < pr["PLIN2"]); lab[to_h] = NEW["HAS1"]["level"]; lab[to_p] = NEW["PLIN2"]["level"]
        TIE = dict(n_both=int(both.sum()), to_HAS1=int(to_h.sum()), to_PLIN2=int(to_p.sum()), rule="both top deciles -> programme with the higher within-lineage percentile rank; exact ties -> HAS1")
    else:
        TIE = dict(n_consensus_both_states_left_unchanged=int(both.sum()), rule="consensus call = all three evidence lines; cells called for both states keep clusterName")
    TIE["n_flag"] = {k: int(flag[k].sum()) for k in SIGN}; TIE["n_flag_by_dataset"] = {k: C.loc[flag[k]].groupby("dataset", observed=True).size().to_dict() if "dataset" in C else {} for k in SIGN}
    for k, v in SIGN.items():
        z_ = C[f"{v}_nullz"]; thr = z_.quantile(0.9); n_ = int(C[f"{k}_topdecile"].sum())
        print(f"{k} ({ST[k]}): top decile {n_} / {len(C):,} discovery lineage cells (null-z threshold {thr:.3f}); flag == (nullz >= q90): {(C[f'{k}_topdecile'] == (z_ >= thr)).mean():.4f}; consensus cells {int(C[f'{k}_consensus'].sum())}; cells carrying this state's flag {int(flag[k].sum())}")
    print(TIE)
    cats0 = list(A.obs.clusterName.cat.categories); pos = max(cats0.index(f) for f in FIB) + 1
    CATS = cats0[:pos] + [NEW["HAS1"]["level"], NEW["PLIN2"]["level"]] + cats0[pos:]
    v = A.obs.clusterName.astype(str).copy(); v.loc[lab.dropna().index] = lab.dropna().values
    A.obs[COL] = pd.Categorical(v.values, categories=CATS)
    for nm, k in [("HAS1", "HAS1prog_score_nullz"), ("PLIN2", "PLIN2prog_score_nullz")]: A.obs[k] = C[f"{SIGN[nm]}_nullz"].reindex(A.obs_names).astype(float).values
    for nm in ("HAS1", "PLIN2"): A.obs[f"{nm}prog_top_decile"] = C[f"{nm}_topdecile"].reindex(A.obs_names).fillna(False).astype(bool).values
    A.obs["HAS1high_consensus"] = C.HAS1_consensus.reindex(A.obs_names).fillna(False).astype(bool).values; A.obs["PLIN2pos_consensus"] = C.PLIN2_consensus.reindex(A.obs_names).fillna(False).astype(bool).values
    assert A.obs.loc[~is_t, ["HAS1prog_score_nullz", "PLIN2prog_score_nullz"]].isna().all().all() and A.obs.loc[is_t, "HAS1prog_score_nullz"].notna().all()
    CNT = A.obs[COL].value_counts().reindex(CATS)
    print(CNT[[c for c in CATS if c in FIB or c in [x["level"] for x in NEW.values()]]].to_string())

# %% [markdown]
# ## Colours for the two new levels (CIEDE2000)
# Candidate colours: sRGB grid (step 5 per channel). CIEDE2000 (Sharma et al. 2005; the implementation in `rare_state_core.py` is checked against the published test pairs) to every `clusterColor`.
# Rule: each new level is a shade of its lineage family (CIELAB hue within the window of the design file around the anchor `clusterName` colour), L* 30-78 (visible on white), C* >= 25, dE00 >= 15 to every palette colour;
# the first level maximises the minimum dE00, the second maximises it subject to dE00 >= 25 to the first. Fallback (not needed if the rule finds a pair): Crick palette colours passing the same distances.

# %%
if WRITE:
    PAL = A.obs.groupby("clusterName", observed=True).clusterColor.first().reindex(cats0).astype(str).str.upper().to_dict()
    PLAB = rsc.rgb2lab(np.array([rsc._hex2rgb(h) for h in PAL.values()]))
    anchors = {NEW[k]["level"]: NEW[k]["anchor"] for k in NEW}; hue = {NEW[k]["level"]: NEW[k]["hue_win"] for k in NEW}
    METHOD = "family shades (CIEDE2000 grid search)"
    try:
        NEWCOL = rsc.pick_family_colours(PAL, anchors, hue, de_palette=CP["min_de00_palette"], de_pair=CP["min_de00_pair"], L_range=tuple(CP["L_range"]), C_min=CP["C_min"], step=CP["grid_step"])
    except ValueError as e:
        print("family-shade search failed:", e); METHOD = "fallback: Crick palette"
        cand = [h for h in list(CRICK.values()) + GROUP_BASE + group_palette(18) if isinstance(h, str) and h.startswith("#")]
        cand = [h.upper() for h in dict.fromkeys(cand) if rsc.ciede2000(rsc.rgb2lab(rsc._hex2rgb(h)), PLAB).min() >= CP["min_de00_palette"]]
        pair = next((a_, b_) for a_, b_ in itertools.combinations(cand, 2) if rsc.ciede2000(rsc.rgb2lab(rsc._hex2rgb(a_)), rsc.rgb2lab(rsc._hex2rgb(b_)))[0] >= CP["min_de00_pair"])
        NEWCOL = {NEW["HAS1"]["level"]: pair[0], NEW["PLIN2"]["level"]: pair[1]}
    ALLPAL = {**PAL, **NEWCOL}
    rows = []
    for lv, hx in NEWCOL.items():
        ln = rsc.rgb2lab(rsc._hex2rgb(hx))
        for other, ho in ALLPAL.items():
            if other != lv: rows.append(dict(new_level=lv, new_color=hx, other_level=other, other_color=ho, deltaE00=round(float(rsc.ciede2000(ln, rsc.rgb2lab(rsc._hex2rgb(ho)))[0]), 2)))
    DE = pd.DataFrame(rows).sort_values(["new_level", "deltaE00"]).reset_index(drop=True)
    DE.to_csv(report_tab_path("HAS1_PLIN2_programme_colors_deltaE00"), index=False)
    L1, L2 = NEW["HAS1"]["level"], NEW["PLIN2"]["level"]
    pairDE = float(DE[(DE.new_level == L1) & (DE.other_level == L2)].deltaE00.iloc[0]); minDE = float(DE[~DE.other_level.isin(NEWCOL)].deltaE00.min())
    assert minDE >= CP["min_de00_palette"] and pairDE >= CP["min_de00_pair"], (minDE, pairDE)
    for lv, hx in NEWCOL.items():
        l = rsc.rgb2lab(rsc._hex2rgb(hx))[0]; print(f"{lv}: {hx}  L*={l[0]:.1f} C*={np.hypot(l[1], l[2]):.1f}  nearest: {DE[DE.new_level == lv].head(3)[['other_level', 'deltaE00']].values.tolist()}")
    print(f"method: {METHOD}; min dE00 new vs palette = {minDE:.2f}; dE00 between the two new colours = {pairDE:.2f}")
    table_show(DE[DE.deltaE00 < 30], "HAS1_PLIN2_programme_colors_deltaE00", f"CIEDE2000 distances of the two new colours to the palette colours (shown: dE00 < 30; full table in the download). Minimum against the palette {minDE:.2f}, between the two new colours {pairDE:.2f}.")

# %% [markdown]
# ## Write the columns and save the project object
# Save with the house helper `save_latest` (atomic overwrite, `<file>.md5`, manifest row), after `check_conventions()`.

# %%
if WRITE:
    add_cta_colors(A, COL, ALLPAL)
    assert list(A.uns[f"{COL}_colors"]) == [ALLPAL[c] for c in CATS]
    A.uns["HAS1_PLIN2_annotation"] = json.dumps(dict(decision=ST, decision_summary=GATE, decided_by=design["has1_plin2"]["gate"].get("decided_by"), date_decided=str(design["has1_plin2"]["gate"].get("date")), note=design["has1_plin2"]["gate"].get("note"),
        source=str((OUT / "HAS1_PLIN2_candidate_calls.csv.gz").relative_to(ROOT)), scope="discovery datasets " + ", ".join(K.DISC) + " fibroblast lineage; other cells keep clusterName", levels={k: v["level"] for k, v in NEW.items()},
        n_labelled={v["level"]: int((A.obs[COL] == v["level"]).sum()) for v in NEW.values()}, n_discovery_lineage=int(is_t.sum()), overlap=TIE, colors=NEWCOL, color_method=METHOD,
        min_deltaE00_palette=round(minDE, 2), deltaE00_pair=round(pairDE, 2), notebook=NB, written=datetime.datetime.now().isoformat(timespec="seconds")))
    sr = json.loads(A.uns["sections_run"]) if isinstance(A.uns.get("sections_run"), str) else list(A.uns.get("sections_run", []))
    if SECTION not in sr: sr.append(SECTION)
    A.uns["sections_run"] = json.dumps(sr)
    check_conventions(A)
    OBJ_SAVED, MD5_NEW = save_latest(A, design, ROOT, "geosketch" if use_gs else "full", NB)
    n_disc = int(is_t.sum()); del A

# %%
if WRITE:
    B = ad.read_h5ad(OBJ_SAVED, backed="r")
    assert md5sum(OBJ_SAVED) == MD5_NEW == Path(str(OBJ_SAVED) + ".md5").read_text().split()[0]
    man = pd.read_csv(OBJ_SAVED.parent / "h5ad_md5_manifest.tsv", sep="\t"); assert man.iloc[-1].md5 == MD5_NEW and man.iloc[-1].notebook == NB
    ob = B.obs; NEWLV = [x["level"] for x in NEW.values()]
    assert list(ob[COL].cat.categories) == CATS and list(B.uns[f"{COL}_colors"]) == [ALLPAL[c] for c in CATS]
    assert (ob.groupby(COL, observed=True)[f"{COL}_color"].nunique() == 1).all()
    assert (ob[COL].astype(str).map(ALLPAL) == ob[f"{COL}_color"]).all()
    rest = ~ob[COL].isin(NEWLV)
    assert (ob.loc[rest, COL].astype(str) == ob.loc[rest, "clusterName"].astype(str)).all()
    assert ob.loc[ob[COL].isin(NEWLV), K.DS].astype(str).isin(K.DISC).all() and ob.loc[ob[COL].isin(NEWLV), "clusterName"].astype(str).isin(FIB).all()
    assert ob.HAS1prog_score_nullz.notna().sum() == n_disc and ob.PLIN2prog_score_nullz.notna().sum() == n_disc
    print(f"re-opened {OBJ_SAVED.name}: md5 {MD5_NEW}; last_written_by {B.uns['last_written_by']}; sections_run tail {json.loads(B.uns['sections_run'])[-2:]}")
    XT = pd.crosstab(ob[COL], ob[K.GRP], margins=True, margins_name="total").reindex(CATS + ["total"]); XT.index.name = COL; XT.to_csv(report_tab_path("HAS1_PLIN2_annotation_counts_by_group"))
    XD = pd.crosstab(ob[COL], ob[K.DS]).reindex(CATS); XD.index.name = COL; XD.to_csv(report_tab_path("HAS1_PLIN2_annotation_counts_by_dataset"))
    print(XT.loc[FIB + NEWLV + ["total"]].to_string())
    NOTE = object_note(B, use_gs)
    table_show(XT.reset_index(), "HAS1_PLIN2_annotation_counts_by_group", f"Cells per level of `{COL}` and diagnosis ({NOTE}).")
    table_show(XD.reset_index(), "HAS1_PLIN2_annotation_counts_by_dataset", f"Cells per level of `{COL}` and dataset ({NOTE}); the new levels exist in the discovery datasets only.")
    pd.DataFrame([dict(level=lv, color=hx, family_anchor=NEW[k]["anchor"], anchor_color=PAL[NEW[k]["anchor"]], rule=(f"top decile of {SIGN[k]} null z within the discovery lineage" if ST[k] == "programme" else "consensus call of all three evidence lines"),
                       min_deltaE00_palette=round(float(DE[(DE.new_level == lv) & ~DE.other_level.isin(NEWCOL)].deltaE00.min()), 2), deltaE00_pair=round(pairDE, 2), method=METHOD, column=COL, notebook=NB)
                  for k, (lv, hx) in zip(NEW, NEWCOL.items())]).to_csv(REPO / "design" / "HAS1_PLIN2_programme_colors.csv", index=False)
    print(f"design colour sheet: {REPO / 'design' / 'HAS1_PLIN2_programme_colors.csv'}")

# %% [markdown]
# ## UMAP: all cells and fibroblast zoom

# %%
if WRITE:
    xy = np.asarray(B.obsm["X_umap"])[:, :2]; labs = ob[COL].astype(str).values; colv = ob[f"{COL}_color"].values
    isnew = np.isin(labs, list(NEWCOL)); order = np.r_[np.where(~isnew)[0][np.random.default_rng(0).permutation((~isnew).sum())], np.where(isnew)[0]]
    fig, axs = plt.subplots(1, 2, figsize=(17, 7.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    axs[0].scatter(xy[order, 0], xy[order, 1], c=colv[order], s=np.where(isnew[order], 2.5, 0.8), linewidths=0, rasterized=True)
    axs[0].legend(handles=[Line2D([0], [0], marker="o", ls="", color=ALLPAL[c], label=f"{c} ({CNT[c]:,})", markersize=5) for c in CATS], loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=6.5, ncol=2)
    axs[0].set_title(f"{COL}\n{NOTE}; UMAP = obsm['X_umap']", loc="left", fontsize=11)
    F = ad.read_h5ad(OUT / "fib_compartment_subset.h5ad", backed="r")
    fxy_all = np.asarray(F.obsm["X_umap_fibsub"])[:, :2]; keep = ~np.isnan(fxy_all).any(1)     # sub-UMAP is defined for the discovery fibroblast-lineage cells only
    assert keep.sum() == n_disc and (F.obs.compartment[keep] == "fibroblast").all()
    fxy = fxy_all[keep]; fl = ob[COL].reindex(F.obs_names[keep]).astype(str).values
    fcol = np.array([ALLPAL.get(l, NS_GREY) if l in FIB or l in NEWCOL else NS_GREY for l in fl])
    fo = np.argsort(np.select([np.isin(fl, list(NEWCOL)), np.isin(fl, FIB)], [2, 1], 0), kind="stable")
    axs[1].scatter(fxy[fo, 0], fxy[fo, 1], c=fcol[fo], s=np.where(np.isin(fl[fo], list(NEWCOL)), 6, 3), linewidths=0, rasterized=True)
    zl = FIB + list(NEWCOL)
    axs[1].legend(handles=[Line2D([0], [0], marker="o", ls="", color=ALLPAL[c], label=f"{c} ({CNT[c]:,})", markersize=6) for c in zl], loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8)
    axs[1].set_title(f"Fibroblast zoom (chapter-03 sub-UMAP X_umap_fibsub)\n{int(keep.sum()):,} discovery fibroblast-lineage cells", loc="left", fontsize=11)
    for a_ in axs: a_.set_xticks([]); a_.set_yticks([]); a_.grid(False); a_.set_xlabel("UMAP 1"); a_.set_ylabel("UMAP 2")
    fig.tight_layout()
    fig_show(fig, "umap_cta_celltypes_including_HAS1_and_PLIN2_Fibs",
             f"Left: all cells coloured by `{COL}` ({NOTE}); the new levels are drawn on top. Right: fibroblast-lineage sub-UMAP of the discovery datasets with the same colours. Decision: {GATE} {ST} "
             f"(PLIN2+: {'consensus of three evidence lines' if ST['PLIN2'] == 'discrete' else 'top decile of the reference-programme null z'}; HAS1: {'consensus of three evidence lines' if ST['HAS1'] == 'discrete' else 'top decile of the reference-programme null z - a programme state, not the published cell type'}).", dpi=300)
    print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
