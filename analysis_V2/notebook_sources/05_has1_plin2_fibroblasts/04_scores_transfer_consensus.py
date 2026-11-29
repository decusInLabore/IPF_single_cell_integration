# title: Signature scores, fibroblast-only label transfer and consensus calls
# %% [markdown]
# # Signature scores, fibroblast-only reference transfer and consensus candidate calls
#
# Three independent lines of evidence are collected for every discovery fibroblast-lineage cell (GSE136831, GSE128033) and combined into a **consensus candidate call**; the GSE135893 cells are the held-out validation:
#
# | line | method | call |
# |---|---|---|
# | 1. subcluster enrichment | chapter-03 subcluster (Leiden at the selected resolution) mean signature score above the permutation null **and** above the other fibroblast-lineage cells | subcluster enriched |
# | 2. cell score | per-cell signature score vs 1,000 detection-matched random gene sets (empirical p, BH across the discovery lineage cells) | q < 0.05 |
# | 3. reference transfer | CellTypist logistic regression trained on the four **GSE135893 fibroblast states** (Fibroblasts, Myofibroblasts, HAS1 High, PLIN2+; the in-object author-labelled cells, raw counts normalised to log1p CP10k), restricted to genes detected in >= 5 % of the discovery lineage cells; scANVI/scArches surgery as a second method | label = state, probability >= 0.5 |
#
# Signature score (used for the null): mean log1p(CP10k) of the decontX counts over the positive genes minus the mean over the negative genes. Null sets replace every
# signature gene by a random gene from the same detection-rate bin (20 quantile bins of the discovery lineage detection rate), separately for positive and negative genes.
# AUCell (decoupler) is reported as a rank-based second score. The project object is read only; no column is written to the h5ad.
#
# Leave-one-donor-out (LODO) on the reference is the **held-out validation**: it shows whether the states are predictable on an unseen donor. **All HAS1 High Fibroblasts of GSE135893 come from one
# sample (patient)**, so when that donor is held out the model has no HAS1 High training cells, and when any other donor is held out there are no HAS1 High test cells. The signatures themselves are derived from
# all reference donors (chapter 01), so their separation of the GSE135893 states (section "Reference cells, in-sample") is an in-sample statistic, not a validation.
# The final section of the chapter is the **decision brief** for the analyst gate (discrete state / programme state / not resolvable).
#
# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare gene-set scores with a null of random sets matched for detection, especially in sparse data where a few detected genes drive the score.
# - Validate label transfer on held-out donors of the reference before trusting it on the query; a state seen in one donor cannot be validated this way.
#
# Further reading: [Annotation / label transfer](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"} · [Gene-set scoring](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False   # full object (analyst decision 2026-11-28)
design, samples = setup_chapter("04_scores_transfer_consensus.ipynb")
from has1_plin2 import *
K = hp_consts(design, V2WORK); show(key_framing(design)); show(rn_tables_init())
import time, warnings, yaml, hashlib, sys
import scipy.sparse as sp, scanpy as sc, anndata as ad
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "sc-HAS1-PLIN2-fib-deep-research" / "scripts")); import rare_state_core as rsc
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
REFO = K.WORK / "reference_GSE135893"
BASE = K.WORK / ("geosketch" if use_gs else "full"); OUT = BASE / "identification"
comp = ad.read_h5ad(OUT / "fib_compartment_subset.h5ad")
NOTE = f"full object, discovery fibroblast lineage {int((comp.obs.compartment == 'fibroblast').sum()):,} cells (+ {int((comp.obs.compartment == 'validation').sum()):,} GSE135893 validation, {int((comp.obs.compartment == 'mural_outgroup').sum()):,} mural outgroup cells)"
SIGY = yaml.safe_load((DESIGN_YAML.parent / "HAS1_PLIN2_fib_signatures.yaml").read_text())["signatures"]
LIT = pd.read_csv(DESIGN_YAML.parent / "HAS1_PLIN2_fib_markers.csv")
DETG = pd.read_csv(BASE / "all_genes_fibroblast_detection.csv.gz", index_col=0)
REF_STATES = list(K.STATES); ID = K.H["identification"]
STATE = {"HAS1": dict(sig="HAS1hi_sig", label="HAS1 High Fibroblasts", call="HAS1high_Fibroblast"),
         "PLIN2": dict(sig="PLIN2fib_sig", label="PLIN2+ Fibroblasts", call="PLIN2pos_Fibroblast")}
NL = ID["null_model"]; K_NULL, N_BINS, Q_NUC, Q_SUB = NL["n_sets"], NL["n_bins"], NL["q_cell"], NL["q_subcluster"]
DET_DX, P_TRANSFER, MIN_REF_DONOR, MIN_PCT_TG = K.DET, ID["transfer"]["p_min"], ID["transfer"]["lodo_min_cells"], ID["transfer"]["min_pct_detected_genes"]
SEED = int(NL["seed"]); POS_CTRL = ID["positive_control_set"]
RES = comp.uns["fib_subclustering"]["resolutions"]; RES_SEL = comp.uns["fib_subclustering"]["resolution_selected"]
is_fib = (comp.obs.compartment == "fibroblast").values; is_val = (comp.obs.compartment == "validation").values
genes = comp.var_names; gidx = {g: i for i, g in enumerate(genes)}
SETS = {k: {"positive": [g for g in v["positive"] if g in gidx], "negative": [g for g in v.get("negative", []) or [] if g in gidx]} for k, v in SIGY.items()}
for st, d in LIT.groupby("subtype"):
    SETS[f"lit_{st}"] = {"positive": [g for g in d[d.direction == "pos"].gene if g in gidx], "negative": [g for g in d[d.direction == "neg"].gene if g in gidx]}
SETS = {k: v for k, v in SETS.items() if len(v["positive"]) >= 2}
assert all(f"{d['sig']}" in SETS for d in STATE.values()), "detection-aware signatures missing: run chapter 02 first"
assert POS_CTRL in SETS, f"positive control set {POS_CTRL} missing"
print(NOTE); print(pd.DataFrame({k: {"n_pos": len(v["positive"]), "n_neg": len(v["negative"])} for k, v in SETS.items()}).T.to_string())

# %% [markdown]
# ## Per-cell scores and detection-matched permutation null
#
# For each set: observed score, 1,000 null scores per cell (sparse matrix product), empirical one-sided p = (1 + #null >= observed) / 1,001, null z-score,
# BH q across the fibroblast cells, and the number of positive genes detected in the cell. Subcluster-level null: the subcluster mean of the observed score
# against the subcluster means of the same 1,000 null sets, at every Leiden resolution of chapter 03.

# %%
X = comp.X.tocsr()                                   # log1p CP10k decontX (chapter 03)
det = DETG.fib_pct_dx.reindex(genes).fillna(0).values / 100
cand = np.where(det > 0)[0]
bins = pd.qcut(np.log10(det[cand]), N_BINS, labels=False, duplicates="drop")
bin_of = np.full(len(genes), -1); bin_of[cand] = bins
members = {b: cand[bins == b] for b in np.unique(bins)}
rng = np.random.default_rng(SEED)
def set_matrix(gl, excl, K):
    rows, cols = [], []
    for g in gl:
        b = bin_of[gidx[g]]
        pool = members[b] if b >= 0 else members[min(members)]
        pool = pool[~np.isin(pool, excl)]
        rows.append(rng.choice(pool, K)); cols.append(np.arange(K))
    r = np.concatenate(rows); c = np.concatenate(cols)
    return sp.csr_matrix((np.full(len(r), 1.0 / len(gl)), (r, c)), shape=(len(genes), K))
def obs_vec(gl):
    v = np.zeros(len(genes)); v[[gidx[g] for g in gl]] = 1.0 / len(gl); return v
SC = pd.DataFrame(index=comp.obs_names); NULLS = {}
Xf = X[is_fib]
for k, v in SETS.items():
    excl = np.array([gidx[g] for g in v["positive"] + v["negative"]])
    o = X @ obs_vec(v["positive"]); Np = (X @ set_matrix(v["positive"], excl, K_NULL)).toarray()
    if v["negative"]:
        o = o - X @ obs_vec(v["negative"]); Np = Np - (X @ set_matrix(v["negative"], excl, K_NULL)).toarray()
    p = (1 + (Np >= o[:, None]).sum(1)) / (K_NULL + 1)
    z = (o - Np.mean(1)) / Np.std(1).clip(1e-9)
    q = np.full(len(o), np.nan); q[is_fib] = multipletests(p[is_fib], method="fdr_bh")[1]
    SC[f"{k}_score"], SC[f"{k}_nullz"], SC[f"{k}_p"], SC[f"{k}_q"] = o, z, p, q
    SC[f"{k}_npos_detected"] = np.asarray((comp.layers["decontX_counts"][:, [gidx[g] for g in v["positive"]]] >= DET_DX).sum(1)).ravel()
    NULLS[k] = (o, Np)
print(f"null: {K_NULL} sets per signature, {len(members)} detection bins; scoring done at {(time.time() - T0) / 60:.1f} min")

# %% [markdown]
# ### AUCell (decoupler)
# Rank-based score of the positive and the negative set separately (AUCell, top 5 % of genes per cell); the combined AUCell score is positive minus negative.

# %%
import decoupler as dc
net = pd.DataFrame([(f"{k}__{d}", g) for k, v in SETS.items() for d in ("positive", "negative") for g in v[d]], columns=["source", "target"])
tmp = ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=comp.obs_names), var=pd.DataFrame(index=genes))
dc.mt.aucell(tmp, net=net, tmin=1, verbose=False)
au = tmp.obsm["score_aucell"]; del tmp
for k, v in SETS.items():
    SC[f"{k}_AUCell"] = au[f"{k}__positive"].values - (au[f"{k}__negative"].values if v["negative"] else 0)
fs = SC[is_fib]
summ = pd.DataFrame([dict(signature=k, n_pos=len(v["positive"]), n_neg=len(v["negative"]), pct_cells_q05=round(100 * (fs[f"{k}_q"] < Q_NUC).mean(), 2),
                          n_cells_q05=int((fs[f"{k}_q"] < Q_NUC).sum()), pct_cells_p01=round(100 * (fs[f"{k}_p"] <= 0.01).mean(), 2),
                          median_nullz=round(fs[f"{k}_nullz"].median(), 3), spearman_score_vs_AUCell=round(stats.spearmanr(fs[f"{k}_score"], fs[f"{k}_AUCell"])[0], 3),
                          spearman_vs_decontX_contamination=round(stats.spearmanr(fs[f"{k}_score"], comp.obs.decontX_contamination[is_fib])[0], 3),
                          spearman_vs_total_counts=round(stats.spearmanr(fs[f"{k}_score"], comp.obs.total_counts[is_fib])[0], 3),
                          median_pos_genes_detected=float(fs[f"{k}_npos_detected"].median())) for k, v in SETS.items()])
summ.to_csv(OUT / "signature_null_summary.csv", index=False)
print(summ.to_string(index=False))
show(rn_tables_init())
table_show(summ, "sig_null_summary", f"Signature scores in fibroblast cells against {K_NULL} detection-matched random sets ({NOTE}): % / number of cells with BH q < {Q_NUC} and with empirical p <= 0.01 (expected 1 % by chance), median null z, agreement with AUCell, and correlation with decontX contamination and library size (ambient / depth check).")

# %% [markdown]
# ### Subcluster enrichment at every resolution
# A cluster is **enriched** when (a) its mean score is above the null of cluster means (empirical p, BH over the clusters of that resolution, q < 0.05) and
# (b) its cells score higher than the other fibroblasts (one-sided Wilcoxon, BH q < 0.05, positive difference of medians).

# %%
cell = pd.read_csv(OUT / "fib_subclusters_per_cell.csv.gz", index_col=0).reindex(comp.obs_names[is_fib])
er = []
for k in SETS:
    o, Np = NULLS[k]; of, Nf = o[is_fib], Np[is_fib]
    for r in RES:
        lab = cell[f"fsub_r{r}"].astype(str).values
        rows = []
        for c_ in np.unique(lab):
            m = lab == c_
            om, nm = of[m].mean(), Nf[m].mean(0)
            pn = (1 + (nm >= om).sum()) / (K_NULL + 1)
            w = stats.mannwhitneyu(of[m], of[~m], alternative="greater").pvalue
            rows.append(dict(signature=k, resolution=r, cluster=c_, n_cells=int(m.sum()), mean_score=om, null_mean=nm.mean(), null_z=(om - nm.mean()) / max(nm.std(), 1e-9),
                             p_null=pn, delta_median_vs_rest=np.median(of[m]) - np.median(of[~m]), p_vs_rest=w))
        d = pd.DataFrame(rows); d["q_null"] = multipletests(d.p_null, method="fdr_bh")[1]; d["q_vs_rest"] = multipletests(d.p_vs_rest, method="fdr_bh")[1]
        d["enriched"] = (d.q_null < Q_SUB) & (d.q_vs_rest < Q_SUB) & (d.delta_median_vs_rest > 0)
        er.append(d)
ENR = pd.concat(er, ignore_index=True); ENR.to_csv(OUT / "subcluster_signature_enrichment_all_resolutions.csv", index=False, float_format="%.4g")
sel = ENR[ENR.resolution == RES_SEL]
print(sel[sel.signature.isin(["HAS1hi_sig", "PLIN2fib_sig", "HAS1hi_table", "PLIN2fib_table"])].pivot_table(index="cluster", columns="signature", values="null_z").round(2).to_string())
print("enriched clusters at the selected resolution:"); print(sel[sel.enriched].groupby("signature").cluster.apply(list).to_string())
table_show(sel.round(4), "sig_subcluster_enrichment", f"Signature enrichment per fibroblast subcluster (Leiden r = {RES_SEL}): cluster mean score vs {K_NULL} null sets (z, empirical p, BH q) and vs the other fibroblasts (difference of medians, one-sided Wilcoxon, BH q); enriched = both q < {Q_SUB} and positive difference ({NOTE}).")

# %%
fibA = comp[is_fib].copy()
for c in ["HAS1hi_sig_nullz", "PLIN2fib_sig_nullz", "HAS1hi_table_nullz", "PLIN2fib_table_nullz", "lit_Subpleural_fibroblast_nullz", "lit_Lipofibroblast_LIMCH1_pos_nullz"]:
    if c in SC.columns: fibA.obs[c] = SC.loc[fibA.obs_names, c].values
cols_plot = [c for c in ["HAS1hi_sig_nullz", "PLIN2fib_sig_nullz", "HAS1hi_table_nullz", "PLIN2fib_table_nullz", "lit_Subpleural_fibroblast_nullz", "lit_Lipofibroblast_LIMCH1_pos_nullz"] if c in fibA.obs]
items = []                                                   # one figure per signature in a JS-free drop-down
for c in cols_plot:
    v = fibA.obs[c]; lim = np.nanpercentile(np.abs(v), 99)
    xy = fibA.obsm["X_umap_fibsub"]; o_ = np.argsort(v.values)
    fig, ax = plt.subplots(figsize=(7, 5.8))
    s_ = ax.scatter(xy[o_, 0], xy[o_, 1], c=v.values[o_], cmap="RdBu_r", vmin=-lim, vmax=lim, s=3, linewidths=0, rasterized=True)
    plt.colorbar(s_, ax=ax, fraction=0.04, label="z vs null"); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    pq = 100 * (SC.loc[fibA.obs_names, c.replace('_nullz', '_q')] < Q_NUC).mean()
    ax.set_title(f"{c.replace('_nullz', '')}\n{pq:.2f} % cells q < {Q_NUC}", loc="left", fontsize=10)
    ax.set_xlabel("fibroblast sub-UMAP 1"); ax.set_ylabel("fibroblast sub-UMAP 2"); fig.tight_layout()
    base = f"score_subUMAP_nullz_{safe(c.replace('_nullz', ''))}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=c.replace("_nullz", ""), base=base,
                      text=f"{c.replace('_nullz', '')} score on the fibroblast sub-UMAP, as z-score against {K_NULL} detection-matched random gene sets (red = above null); "
                           f"{pq:.2f} % of cells reach BH q < {Q_NUC} ({NOTE})."))
show(rn_dropdown_figures("score_subumap_nullz", items, prompt="Select signature:"))

# %% [markdown]
# ## Fibroblast-only reference: CellTypist
#
# Predictions for the `validation` compartment (GSE135893 cells) are in-sample, because those cells are the training cells; the held-out test is the leave-one-donor-out section below.
#
# Training data: the GSE135893 cells of the four fibroblast states (in-object author labels) (raw counts -> log1p CP10k over all genes), restricted to the genes detected in >= 5 % of the
# project fibroblast cells. Logistic regression (CellTypist, balanced classes, no feature selection). The query is the project compartment (log1p CP10k decontX, same genes);
# the mural outgroup is predicted too as a sanity check (it has no matching class).

# %%
import celltypist
ref = ad.read_h5ad(REFO / "GSE135893_reference_cells.h5ad"); ref = ref[ref.obs.celltype.isin(REF_STATES)].copy()
ref.layers["counts"] = ref.X.copy(); sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
TG = [g for g in DETG.index[DETG.fib_pct_dx >= MIN_PCT_TG] if g in set(ref.var_names) and g in gidx]
print(f"reference: {ref.n_obs:,} cells, {ref.obs.Sample_Name.nunique()} donors; transfer genes (>= 5 % project detection, in both): {len(TG):,}")
HD_ = ref.obs.loc[ref.obs.celltype == "HAS1 High Fibroblasts", "Sample_Name"].unique(); assert len(HD_) == 1, HD_; HD = HD_[0]     # the single HAS1-high donor
print(f"HAS1-high donor: {HD}"); print(pd.crosstab(ref.obs.celltype, ref.obs.Sample_Name.eq(HD).map({True: HD, False: "other donors"})).to_string())
def ct_train(a):
    return celltypist.train(a[:, TG].copy(), labels="celltype", check_expression=False, balance_cell_type=True, feature_selection=False, n_jobs=8, max_iter=500)
t1 = time.time(); MODEL = ct_train(ref); print(f"CellTypist training {time.time() - t1:.0f} s")
MODEL.write(str(OUT / "celltypist_GSE135893_fibroblast_states_detectable_genes.pkl"))
qa = ad.AnnData(X=X[:, [gidx[g] for g in TG]].copy(), obs=pd.DataFrame(index=comp.obs_names), var=pd.DataFrame(index=TG))
pr = celltypist.annotate(qa, model=MODEL, majority_voting=False)
P_CT = pr.probability_matrix.copy(); P_CT.index = comp.obs_names
SC["ct_label"] = pr.predicted_labels.predicted_labels.values; SC["ct_prob"] = P_CT.max(1).values
for s_ in REF_STATES: SC[f"ct_prob_{safe(s_)}"] = P_CT[s_].values
tr = pd.crosstab(comp.obs.fsub.astype(str).where(is_fib, comp.obs.clusterName.astype(str)), SC.ct_label)
tr.to_csv(OUT / "celltypist_fibonly_label_by_subcluster.csv")
print(tr.to_string())
print("project fibroblasts, CellTypist fibroblast-only label (prob >= 0.5):", SC[is_fib].loc[SC[is_fib].ct_prob >= P_TRANSFER, "ct_label"].value_counts().to_dict())

# %% [markdown]
# ### Leave-one-donor-out on the reference
# Each donor with >= 30 fibroblast-state cells is held out in turn; the model is retrained on the other donors (same genes) and predicts the held-out cells.

# %%
donors = ref.obs.Sample_Name.value_counts(); donors = list(donors[donors >= MIN_REF_DONOR].index)
lodo = []
t1 = time.time()
for d_ in donors:
    tr_ = ref[ref.obs.Sample_Name != d_]; te = ref[ref.obs.Sample_Name == d_]
    m_ = ct_train(tr_)
    p_ = celltypist.annotate(te[:, TG].copy(), model=m_, majority_voting=False)
    lodo.append(pd.DataFrame({"donor": d_, "true": te.obs.celltype.values, "pred": p_.predicted_labels.predicted_labels.values,
                              "prob": p_.probability_matrix.max(1).values, "train_has_HAS1": int((tr_.obs.celltype == "HAS1 High Fibroblasts").sum())}))
LODO = pd.concat(lodo, ignore_index=True); LODO.to_csv(OUT / "celltypist_LODO_reference_predictions.csv.gz", index=False)
conf = pd.crosstab(LODO.true, LODO.pred, normalize="index").reindex(index=REF_STATES, columns=REF_STATES).fillna(0)
rec = pd.DataFrame([dict(state=s_, n_test=int((LODO.true == s_).sum()), n_test_donors=LODO[LODO.true == s_].donor.nunique(),
                         recall=round(((LODO.true == s_) & (LODO.pred == s_)).sum() / max((LODO.true == s_).sum(), 1), 3),
                         precision=round(((LODO.true == s_) & (LODO.pred == s_)).sum() / max((LODO.pred == s_).sum(), 1), 3)) for s_ in REF_STATES])
t001 = LODO[LODO.donor == HD]; t001c = pd.crosstab(t001.true, t001.pred)
noT = LODO[LODO.donor != HD]
rec_noT = pd.DataFrame([dict(state=s_, n_test=int((noT.true == s_).sum()), recall_excl_HAS1_donor=round(((noT.true == s_) & (noT.pred == s_)).sum() / max((noT.true == s_).sum(), 1), 3)) for s_ in REF_STATES])
rec = rec.merge(rec_noT[["state", "recall_excl_HAS1_donor"]], on="state")
print(f"LODO: {len(donors)} donors, {time.time() - t1:.0f} s"); print(rec.to_string(index=False)); print(f"{HD} (the HAS1-high donor) held out:"); print(t001c.to_string())
t001c.to_csv(OUT / "celltypist_LODO_HAS1donor_confusion.csv"); rec.to_csv(OUT / "celltypist_LODO_recall.csv", index=False)
table_show(rec, "transfer_LODO_recall", f"CellTypist fibroblast-only model, leave-one-donor-out on GSE135893 ({len(donors)} donors with >= {MIN_REF_DONOR} cells, {len(TG):,} project-detectable genes): recall and precision per state, pooled over held-out donors and excluding the HAS1-high donor. HAS1 High cells exist only in the HAS1-high donor: when it is held out the model has no HAS1 High training cells, so HAS1 High is not predictable on an unseen donor.")

# %% [markdown]
# ## Second method: scANVI / scArches reference mapping
# scVI (batch = reference donor) -> scANVI on the four reference states, then scArches surgery with the project fibroblast compartment as query (batch = `sampleName`,
# rounded decontX counts), same genes. The query model predicts soft labels. Reference and query come from different studies (cross-dataset shift), so this is a cross-check only.

# %%
def _run_scanvi(rq):
    # training runs in a clean python process (lib/scanvi_surgery.py): the rpy2 start-up cell loads libR.so globally, which makes
    # PyTorch training in this kernel ~15x slower (a first in-kernel run spun for 3.6 h on 32 cores without finishing)
    import subprocess, sys, os
    tmp = OUT / "_scanvi_tmp"; tmp.mkdir(exist_ok=True)
    r2 = rq.copy(); r2.X = sp.csr_matrix(np.rint(r2.X.toarray() if sp.issparse(r2.X) else r2.X)); r2.obs = r2.obs[["batch", "label"]].astype(str)
    r2.write_h5ad(tmp / "ref.h5ad")
    qq = ad.AnnData(X=sp.csr_matrix(np.rint(comp.layers["decontX_counts"][:, [gidx[g] for g in TG]].toarray())), obs=pd.DataFrame({"batch": comp.obs.sampleName.astype(str).values, "label": "Unknown"}, index=comp.obs_names), var=pd.DataFrame(index=TG))
    qq.write_h5ad(tmp / "query.h5ad")
    env = dict(os.environ, OMP_NUM_THREADS="8", MKL_NUM_THREADS="8", OPENBLAS_NUM_THREADS="8", SLURM_CPUS_PER_TASK="8")
    r = subprocess.run([sys.executable, str(REPO / "analysis_V2" / "lib" / "scanvi_surgery.py"), str(tmp / "ref.h5ad"), str(tmp / "query.h5ad"), str(tmp / "pred.csv"), str(SEED)],
                       capture_output=True, text=True, env=env, timeout=4 * 3600)
    print(r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "(no stdout)")
    if r.returncode != 0: raise RuntimeError(r.stderr[-1500:])
    sp_ = pd.read_csv(tmp / "pred.csv", index_col=0).reindex(comp.obs_names)
    return sp_

SCANVI_CACHE = OUT / "scanvi_scarches_query_soft_predictions.csv.gz"     # cached: the CPU surgery takes ~20 min; delete the file to recompute
try:
    if SCANVI_CACHE.exists():
        sp_ = pd.read_csv(SCANVI_CACHE, index_col=0).reindex(comp.obs_names); print(f"scANVI predictions read from cache {SCANVI_CACHE.name}")
    else:
        sp_ = None
    import scvi, torch
    torch.set_num_threads(8); scvi.settings.seed = SEED
    rq = ad.AnnData(X=ref.layers["counts"][:, [list(ref.var_names).index(g) for g in TG]].copy(), obs=ref.obs[["celltype", "Sample_Name"]].copy(), var=pd.DataFrame(index=TG))
    rq.obs["batch"] = rq.obs.Sample_Name.astype(str); rq.obs["label"] = rq.obs.celltype.astype(str)
    t1 = time.time()
    if sp_ is None:
        sp_ = _run_scanvi(rq); sp_.to_csv(SCANVI_CACHE, float_format="%.5g")
    SC["scanvi_label"] = sp_.idxmax(1).values; SC["scanvi_prob"] = sp_.max(1).values
    for s_ in REF_STATES: SC[f"scanvi_prob_{safe(s_)}"] = sp_[s_].values if s_ in sp_ else np.nan
    print(f"scANVI/scArches {time.time() - t1:.0f} s"); SCANVI_OK = True
    print(pd.crosstab(comp.obs.fsub.astype(str).where(is_fib, comp.obs.clusterName.astype(str)), SC.scanvi_label).to_string())
    print("agreement CellTypist vs scANVI (fibroblasts):", round(float((SC.ct_label[is_fib] == SC.scanvi_label[is_fib]).mean()), 3))
except Exception as e:
    print("scANVI/scArches skipped:", type(e).__name__, str(e)[:300]); SCANVI_OK = False

# %%
fig, axs = plt.subplots(1, 3, figsize=(20, 5.6))
pal_ref = {"Fibroblasts": "#3264B9", "Myofibroblasts": "#B9E66E", "HAS1 High Fibroblasts": "#C669FF", "PLIN2+ Fibroblasts": "#FAE618"}
fibA.obs["ct_label"] = SC.loc[fibA.obs_names, "ct_label"].values; fibA.obs["ct_prob"] = SC.loc[fibA.obs_names, "ct_prob"].values
embedding_plot(fibA, "X_umap_fibsub", "ct_label", "CellTypist, GSE135893 fibroblast states only", f"{len(TG):,} project-detectable genes", palette=pal_ref, ax=axs[0], size=3)
embedding_plot(fibA, "X_umap_fibsub", "ct_prob", "CellTypist maximum probability", "", ax=axs[1], size=3)
sns.heatmap(conf, annot=True, fmt=".2f", cmap="Blues", ax=axs[2], cbar=False); axs[2].set_xlabel("predicted (held-out donor)"); axs[2].set_ylabel("reference label")
axs[2].set_title(f"Reference LODO ({len(donors)} donors); HAS1 High = 1 donor", loc="left", fontsize=11)
for a in axs[:2]: a.set_xlabel("fibroblast sub-UMAP 1"); a.set_ylabel("fibroblast sub-UMAP 2")
fig.tight_layout()
fig_show(fig, "transfer_celltypist_fibonly", f"Fibroblast-only CellTypist transfer: predicted GSE135893 state and probability on the project fibroblast sub-UMAP ({NOTE}); right, row-normalised confusion matrix of the leave-one-donor-out test on the reference.")

# %% [markdown]
# ## Reference cells, in-sample
# The signatures are derived from the GSE135893 cells (chapter 01), so these statistics are **in-sample**: how well the null z of each signature separates the reference states in the GSE135893 cells of the
# object (AUROC of the state against the other three fibroblast states, one-sided Mann-Whitney). They show that the signatures work as scores on reference cells; they are **not** a validation.
# The held-out validation of the transfer is the leave-one-donor-out test above.

# %%
V = comp.obs.loc[is_val, [K.REFCOL, "sampleName"]].copy(); V = V[V[K.REFCOL].astype(str).isin(REF_STATES)]
rows_ = []
for nm, d in STATE.items():
    z = SC.loc[V.index, f"{d['sig']}_nullz"]; y = (V[K.REFCOL].astype(str) == d["label"]).values
    if y.sum() and (~y).sum():
        u = stats.mannwhitneyu(z[y], z[~y], alternative="greater")
        rows_.append(dict(signature=d["sig"], state=d["label"], n_state=int(y.sum()), n_other=int((~y).sum()), AUROC=u.statistic / (y.sum() * (~y).sum()), p=u.pvalue,
                          median_nullz_state=float(z[y].median()), median_nullz_other=float(z[~y].median()), in_sample=True))
VALTAB = pd.DataFrame(rows_); VALTAB.to_csv(OUT / "reference_cells_in_sample_signature_separation.csv", index=False)
print(VALTAB.round(4).to_string(index=False))
table_show(VALTAB.round(4), "reference_in_sample_separation", f"In-sample separation of the GSE135893 fibroblast states by the detection-aware signature null z (AUROC of the state vs the other three states). The signatures were derived from these cells: not a validation ({NOTE}).")

# %% [markdown]
# ## Consensus candidate calls
#
# Per state (HAS1-high: `HAS1hi_sig` + "HAS1 High Fibroblasts"; PLIN2+: `PLIN2fib_sig` + "PLIN2+ Fibroblasts"), a fibroblast cell is a **consensus candidate** when
# all three lines agree: its subcluster (r = 1.0) is enriched, its own score is above the null (q < 0.05) and the CellTypist label is that state with probability >= 0.5.
# Two-of-three and score-defined states (top decile of the null z within fibroblasts, option B) are reported alongside.

# %%
F = SC[is_fib].copy(); F["subcluster"] = cell.fsub.astype(str).values
ob = comp.obs.loc[is_fib]
for c in ["clusterName", "sampleName", "meta_Patient", "meta_Diagnosis", "meta_Dataset", "decontX_contamination", "scDblFinder_score", "scDblFinder_class", "total_counts"]:
    F[c] = ob[c].values
for nm, d in STATE.items():
    s_ = d["sig"]
    enr = set(sel[(sel.signature == s_) & sel.enriched].cluster)
    F[f"{nm}_c1_subcluster_enriched"] = F.subcluster.astype(str).str.replace(r"^F", "", regex=True).isin({str(c).removeprefix("F") for c in enr})   # enrichment table uses cluster ids "9", cells carry "F9"
    F[f"{nm}_c2_score_above_null"] = F[f"{s_}_q"] < Q_NUC
    F[f"{nm}_c3_transfer"] = (F.ct_label == d["label"]) & (F.ct_prob >= P_TRANSFER)
    if SCANVI_OK: F[f"{nm}_scanvi_agrees"] = (F.scanvi_label == d["label"]) & (F.scanvi_prob >= P_TRANSFER)
    cc = F[[f"{nm}_c1_subcluster_enriched", f"{nm}_c2_score_above_null", f"{nm}_c3_transfer"]]
    F[f"{nm}_n_lines"] = cc.sum(1); F[f"{nm}_consensus"] = F[f"{nm}_n_lines"] == 3
    F[f"{nm}_topdecile"] = F[f"{s_}_nullz"] >= F[f"{s_}_nullz"].quantile(0.9)
F["consensus_call"] = np.select([F.HAS1_consensus & F.PLIN2_consensus, F.HAS1_consensus, F.PLIN2_consensus], ["ambiguous_HAS1_PLIN2", STATE["HAS1"]["call"], STATE["PLIN2"]["call"]], default="none")
F["proposed_label"] = np.where(F.consensus_call.isin([STATE["HAS1"]["call"], STATE["PLIN2"]["call"]]), F.consensus_call, F.clusterName)
cnt = []
for nm in STATE:
    for lvl, m in [("c1 subcluster enriched", F[f"{nm}_c1_subcluster_enriched"]), ("c2 score above null (q<0.05)", F[f"{nm}_c2_score_above_null"]),
                   ("c3 CellTypist label p>=0.5", F[f"{nm}_c3_transfer"]), ("scANVI label p>=0.5", F.get(f"{nm}_scanvi_agrees", pd.Series(False, index=F.index))),
                   (">= 2 of 3 lines", F[f"{nm}_n_lines"] >= 2), ("consensus (3 of 3)", F[f"{nm}_consensus"]), ("score top decile (option B)", F[f"{nm}_topdecile"])]:
        sub = F[m]; vc = sub["meta_Patient"].astype(str).value_counts()
        cnt.append(dict(state=nm, evidence=lvl, n_cells=int(m.sum()), pct_fibroblasts=round(100 * m.mean(), 2), n_patients=int((vc > 0).sum()), n_patients_ge5=int((vc >= 5).sum()),
                        top_patient_share=round(vc.iloc[0] / len(sub), 3) if len(sub) else np.nan, n_samples=sub.sampleName.nunique(),
                        n_Control=int((sub.meta_Diagnosis == "Control").sum()), n_IPF=int((sub.meta_Diagnosis == "IPF").sum()),
                        **{f"n_{d_}": int((sub.meta_Dataset.astype(str) == d_).sum()) for d_ in K.DISC}))
CNT = pd.DataFrame(cnt); CNT.to_csv(OUT / "candidate_call_counts.csv", index=False)
print(CNT.to_string(index=False))
table_show(CNT, "consensus_counts", f"Candidate cells per evidence line and state ({NOTE}): cells, % of fibroblasts, patients (any / >= 5 cells), largest single-patient share, samples, Control / IPF and per dataset.")

# %% [markdown]
# ## Validation
#
# For each candidate set (consensus if any, otherwise >= 2 of 3 lines, and the score-defined top decile): patients and cores, scDblFinder score and decontX
# contamination vs the other fibroblasts (two-sided Wilcoxon), and a dot plot of positive and negative markers against the other fibroblasts and the mural outgroup.

# %%
val = []
groups = {}
for nm in STATE:
    for tag, m in [("consensus", F[f"{nm}_consensus"]), ("ge2lines", F[f"{nm}_n_lines"] >= 2), ("topdecile", F[f"{nm}_topdecile"])]:
        groups[f"{nm}_{tag}"] = m
        if m.sum() < 3: val.append(dict(set=f"{nm}_{tag}", n=int(m.sum()))); continue
        r_ = dict(set=f"{nm}_{tag}", n=int(m.sum()))
        for q_ in ["decontX_contamination", "scDblFinder_score", "total_counts"]:
            r_[f"median_{q_}_set"] = round(F.loc[m, q_].median(), 4); r_[f"median_{q_}_rest"] = round(F.loc[~m, q_].median(), 4)
            r_[f"p_{q_}"] = float(stats.mannwhitneyu(F.loc[m, q_], F.loc[~m, q_]).pvalue)
        r_["pct_scDblFinder_doublet_set"] = round(100 * (F.loc[m, "scDblFinder_class"].astype(str) == "doublet").mean(), 2)
        r_["pct_IPF_set"] = round(100 * (F.loc[m, "meta_Diagnosis"] == "IPF").mean(), 1); r_["pct_IPF_rest"] = round(100 * (F.loc[~m, "meta_Diagnosis"] == "IPF").mean(), 1)
        sub_ipf = F.groupby("meta_Patient", observed=True).apply(lambda x: m[x.index].mean()); grp_s = F.drop_duplicates("meta_Patient").set_index("meta_Patient").meta_Diagnosis
        a_, b_ = sub_ipf[grp_s.reindex(sub_ipf.index) == "IPF"], sub_ipf[grp_s.reindex(sub_ipf.index) == "Control"]
        r_["patient_fraction_IPF_median"] = round(a_.median(), 4); r_["patient_fraction_Control_median"] = round(b_.median(), 4); r_["p_patient_IPF_vs_Control"] = float(stats.mannwhitneyu(a_, b_).pvalue)
        r_["main_clusterName"] = F.loc[m, "clusterName"].value_counts().index[0]; r_["pct_main_clusterName"] = round(100 * F.loc[m, "clusterName"].value_counts(normalize=True).iloc[0], 1)
        val.append(r_)
VAL = pd.DataFrame(val); VAL.to_csv(OUT / "candidate_validation_qc.csv", index=False)
print(VAL.to_string(index=False))
table_show(VAL.round(4), "candidate_validation", f"Validation of the candidate sets ({NOTE}): decontX contamination, scDblFinder score and library size vs the other fibroblasts (two-sided Wilcoxon), % doublet calls, % IPF, per-patient candidate fraction IPF vs Control (Wilcoxon over patients), and the main clusterName.")

# %%
dot_sets = [f"HAS1_{'consensus' if F.HAS1_consensus.sum() >= 10 else 'ge2lines' if (F.HAS1_n_lines >= 2).sum() >= 10 else 'topdecile'}",
            f"PLIN2_{'consensus' if F.PLIN2_consensus.sum() >= 10 else 'ge2lines' if (F.PLIN2_n_lines >= 2).sum() >= 10 else 'topdecile'}", "HAS1_topdecile", "PLIN2_topdecile"]
dot_sets = list(dict.fromkeys(dot_sets))
dd = []
for g_ in dot_sets:
    a_ = comp[F.index[groups[g_]]]; a_.obs["dot_group"] = g_; dd.append(a_)
rest = comp[F.index[~np.any([groups[g_] for g_ in dot_sets], axis=0)]]; rest.obs["dot_group"] = "other fibroblasts"
outg = comp[(comp.obs.compartment == "mural_outgroup").values]; outg.obs["dot_group"] = "mural outgroup"
DA = ad.concat(dd + [rest, outg], merge="first"); DA.obs["dot_group"] = pd.Categorical(DA.obs.dot_group, categories=dot_sets + ["other fibroblasts", "mural outgroup"])
gs_ = set(DA.var_names)
DMK = {"HAS1 table +": [g for g in SIGY["HAS1hi_table"]["positive"] if g in gs_], "HAS1hi_sig +": SETS["HAS1hi_sig"]["positive"][:8], "HAS1hi_sig -": SETS["HAS1hi_sig"]["negative"][:6],
       "PLIN2 table +": [g for g in SIGY["PLIN2fib_table"]["positive"] if g in gs_], "PLIN2fib_sig +": SETS["PLIN2fib_sig"]["positive"][:8], "PLIN2fib_sig -": SETS["PLIN2fib_sig"]["negative"][:6],
       "neg. (table)": ["ACTA2", "TAGLN"], "mural": ["PDGFRB", "RGS5", "MYH11"]}
seen = set(); DMK2 = {}
for k_, v_ in DMK.items():
    v2 = [g for g in v_ if g not in seen]; seen |= set(v2)
    if v2: DMK2[k_] = v2
axd = sc.pl.dotplot(DA, DMK2, groupby="dot_group", use_raw=False, standard_scale="var", show=False, figsize=(26, 4.2), cmap="Blues")
fig = axd["mainplot_ax"].figure
fig_show(fig, "validation_marker_dotplot", f"Validation dot plot: positive and negative markers (user table, detection-aware signatures) in the candidate sets, the other fibroblasts and the mural outgroup (log1p CP10k decontX, scaled per gene; {NOTE}).")

# %%
fig, axs = plt.subplots(1, 2, figsize=(16, 5))
for i, nm in enumerate(STATE):
    t_ = pd.DataFrame({"top decile": F.groupby("meta_Patient", observed=True)[f"{nm}_topdecile"].mean() * 100, ">= 2 lines": F.groupby("meta_Patient", observed=True)[f"{nm}_n_lines"].apply(lambda x: (x >= 2).mean() * 100),
                       "consensus": F.groupby("meta_Patient", observed=True)[f"{nm}_consensus"].mean() * 100})
    gs2 = F.drop_duplicates("meta_Patient").set_index("meta_Patient").meta_Diagnosis
    t_ = t_.loc[sorted(t_.index, key=lambda s: (gs2[s], str(s)))]
    t_.plot.bar(ax=axs[i], color=["#7DD2FF", "#3264B9", "#C669FF"], width=0.8)
    axs[i].set_xticklabels([f"{s} ({gs2[s][0]})" for s in t_.index], rotation=70, ha="right", fontsize=7); axs[i].set_ylabel("% of patient's fibroblast cells")
    axs[i].set_title(f"{STATE[nm]['call']} candidates per patient", loc="left", fontsize=11); axs[i].legend(frameon=False, fontsize=8); axs[i].set_xlabel("")
fig.tight_layout()
fig_show(fig, "candidates_per_patient", f"Candidate cells per patient (C = Control, I = IPF) as % of the patient's fibroblast cells: score top decile (option B), >= 2 of 3 evidence lines, and consensus ({NOTE}).")

# %% [markdown]
# ## Decision brief for the analyst gate
# Per state, the evidence is compared with the gate rules of the design file (`has1_plin2.gate`; skill `rare_state_core.decision_gate`): **discrete** = >= 30 consensus cells from >= 3 patients and the
# defining marker (HAS1 / PLIN2) detected in >= 1 % of the discovery lineage cells; **programme** = no discrete support, but the positive control (LIMCH1+ lipofibroblast literature set) shows that the score has power
# (>= 10 % of cells q < 0.05) and the top decile of the score is multi-patient (>= 3 patients with >= 5 cells, largest patient share < 0.5); otherwise **not resolvable**.
# The table is the evidence; the choice is the analyst's. After the decision, record `has1_plin2.gate.decision` (discrete | programme | none), `decided_by`, `date` and `note` in `design/IPF578.design.yaml`; chapter 05 stops until that is done.

# %%
G_ = K.H["gate"]; rows_ = []
pc = 100 * (SC.loc[is_fib, f"{POS_CTRL}_q"] < Q_NUC).mean()
for nm, d in STATE.items():
    cons = F[f"{nm}_consensus"]; n_c = int(cons.sum()); n_pat = int(F.loc[cons, "meta_Patient"].nunique()); mk = {"HAS1": "HAS1", "PLIN2": "PLIN2"}[nm]
    mp = float(DETG.loc[mk, "fib_pct_dx"]) if mk in DETG.index else float("nan")
    q05 = 100 * (F[f"{d['sig']}_q"] < Q_NUC).mean(); td = F[f"{nm}_topdecile"]; vc = F.loc[td, "meta_Patient"].value_counts()
    prog_ok = bool((vc >= 5).sum() >= G_["programme"]["min_patients"] and vc.iloc[0] / max(int(td.sum()), 1) < G_["programme"]["max_patient_share"])
    gate = rsc.decision_gate(n_c, int((F[f"{nm}_n_lines"] >= 2).sum()), n_pat, q05, pc, mp, min_consensus=G_["discrete"]["min_consensus_cells"], min_subjects=G_["discrete"]["min_patients"],
                             min_marker_pct=G_["discrete"]["min_marker_pct_detected"], min_control_pct=G_["programme"]["min_positive_control_pct_q05"])
    if gate == "programme" and not prog_ok: gate = "not_resolvable"
    r_ = rec.set_index("state").loc[d["label"]]
    rows_.append(dict(state=d["call"], consensus_cells=n_c, consensus_patients=n_pat, cells_ge2_lines=int((F[f"{nm}_n_lines"] >= 2).sum()), defining_marker=mk, marker_pct_detected=round(mp, 3),
                      pct_cells_q05=round(q05, 2), positive_control_pct_q05=round(pc, 1), topdecile_patients_ge5=int((vc >= 5).sum()), topdecile_max_patient_share=round(float(vc.iloc[0] / max(int(td.sum()), 1)), 3),
                      topdecile_multi_patient=prog_ok, LODO_recall=r_.recall, LODO_test_donors=int(r_.n_test_donors), reference_donors_with_state=int(ref.obs[ref.obs.celltype == d["label"]].Sample_Name.nunique()),
                      rule_outcome=gate))
BRIEF = pd.DataFrame(rows_); BRIEF.to_csv(OUT / "decision_brief.csv", index=False); print(BRIEF.T.to_string())
oc = set(BRIEF.rule_outcome)
REC = ("A (discrete states)" if oc == {"discrete"} else "B (programme states)" if "programme" in oc and "discrete" not in oc else "C (not resolvable, no new level)" if oc == {"not_resolvable"} else "mixed: decide per state (the design file holds one decision)")
table_show(BRIEF.T.reset_index().rename(columns={"index": "evidence"}).astype(str), "decision_brief", f"Decision brief ({NOTE}): evidence per state and the outcome of the gate rules; options A = discrete states, B = programme states (top decile of the score within the lineage), C = not resolvable (no new level). Rule-based recommendation: {REC}. The reference HAS1-high state comes from one donor, so its signature is provisional whatever the outcome.")
show(f"**Rule-based recommendation: option {REC}.** The analyst decides and records `has1_plin2.gate.decision` in the design file.")

# %% [markdown]
# ## Candidate-call table (keyed by cell id)
# This table would populate the new obs column `cta_celltypes_including_HAS1_and_PLIN2_Fibs` after the analyst's decision (`proposed_label` = consensus call for
# candidate cells, else the `clusterName`). It is not written to the h5ad in this phase.

# %%
keep_cols = (["clusterName", "subcluster", "sampleName", "meta_Patient", "meta_Diagnosis", "meta_Dataset", "decontX_contamination", "scDblFinder_score", "scDblFinder_class"] +
             [f"{k}_{x}" for k in SETS for x in ("score", "nullz", "p", "q", "AUCell", "npos_detected")] +
             ["ct_label", "ct_prob"] + [f"ct_prob_{safe(s_)}" for s_ in REF_STATES] +
             (["scanvi_label", "scanvi_prob"] + [f"scanvi_prob_{safe(s_)}" for s_ in REF_STATES] if SCANVI_OK else []) +
             [c for nm in STATE for c in F.columns if c.startswith(f"{nm}_c") or c in (f"{nm}_n_lines", f"{nm}_consensus", f"{nm}_topdecile", f"{nm}_scanvi_agrees")] +
             ["consensus_call", "proposed_label"])
CAND = F[keep_cols].copy(); CAND.index.name = "cell_id"
CAND.to_csv(OUT / "HAS1_PLIN2_candidate_calls.csv.gz", float_format="%.5g")
SC.index.name = "cell_id"; SC.to_csv(OUT / "compartment_scores_transfer_all_cells.csv.gz", float_format="%.5g")
print(f"candidate-call table: {len(CAND):,} fibroblast cells x {CAND.shape[1]} columns; consensus calls: {CAND.consensus_call.value_counts().to_dict()}")
h = hashlib.md5()
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
with open(OBJ, "rb") as fh:
    for chunk in iter(lambda: fh.read(2**24), b""): h.update(chunk)
print(f"project object {OBJ.name} read only: unchanged = {h.hexdigest() == Path(str(OBJ) + '.md5').read_text().split()[0]}")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
