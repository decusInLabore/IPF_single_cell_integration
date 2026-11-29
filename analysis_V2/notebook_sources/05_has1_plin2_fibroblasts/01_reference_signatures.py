# title: Reference signatures from GSE135893 (Habermann et al. 2020)
# %% [markdown]
# # Reference signatures of HAS1-high and PLIN2+ fibroblasts (GSE135893)
#
# Habermann et al. (Sci Adv 2020, GEO **GSE135893**, scRNA-seq of 10 control and 20 pulmonary-fibrosis lungs) described two fibroblast states: **HAS1-high fibroblasts** and
# **PLIN2+ (lipofibroblast-like) fibroblasts**. The GSE135893 cells are part of the project 578 object (obs `cta_author_GSE135893`, the authors' labels; raw UMI counts in the layer `counts`), so the
# reference is taken **from the object itself** and nothing is downloaded. This chapter derives reference gene signatures of both states from these cells, so that chapter 02 can keep the genes that are
# detected, and not ambient, in the discovery cohorts (GSE136831, GSE128033). The GSE135893 cells are never part of the discovery set: they are the held-out validation (leave-one-donor-out, chapter 04).
#
# | step | input | method |
# |---|---|---|
# | reference cells | object cells with `cta_author_GSE135893` in the four fibroblast states (plus smooth muscle, mesothelial, macrophage and AT2 cells for the detection comparison of chapter 02) | read from `IPF578_full.h5ad` (read only), counts layer |
# | population counts | state x `meta_Diagnosis` x `sampleName` | cells and samples per state; samples with >= 10 cells (one sample = one patient in GSE135893) |
# | PLIN2+ DE (primary) | pseudobulk per sample x state (PLIN2+ vs all other fibroblast states pooled), samples with >= 10 cells in both | edgeR quasi-likelihood, paired design `~ sample + group` |
# | HAS1-high DE | **all HAS1-high cells come from one sample**, so no donor-replicated test exists | (a) edgeR QL of the single HAS1-high pseudobulk against the other-fibroblast pseudobulks of all samples (is the profile outside the between-donor range?); (b) cell-level Wilcoxon within that sample (HAS1-high vs its other fibroblasts) |
# | consensus | both tests significant in the same direction | FDR < 0.05, \|log2FC\| > 1, detected in >= 20 % of the cells of the higher group |
#
# "Other fibroblast states" = `Fibroblasts`, `Myofibroblasts` and the respective other state (`PLIN2+ Fibroblasts` or `HAS1 High Fibroblasts`); smooth muscle and mesothelial cells are not part of the comparison.
# The reference and the discovery cohorts are different studies (chemistry, depth, dissociation): detection in the discovery cohorts is assessed in chapter 02 (cross-dataset shift).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Differential expression between cell states is tested on pseudobulks with the donor as replicate (paired when both states come from the same donors); cell-level tests treat cells as replicates and are anti-conservative.
# - A population that comes from a single donor cannot be separated from that donor's individual biology: its signature is provisional and is checked against the between-donor variation of the other fibroblasts.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False   # the book runs on the full object
design, samples = setup_chapter("01_reference_signatures.ipynb")
from has1_plin2 import *
K = hp_consts(design, V2WORK); show(key_framing(design)); show(rn_tables_init())
import time, warnings
import scipy.sparse as sp, fast_matrix_market as fmm, anndata as ad, scanpy as sc
import matplotlib.pyplot as plt, seaborn as sns
warnings.filterwarnings("ignore")
T0 = time.time()
RF = K.H["reference"]; FIB = list(K.STATES); MINC = int(RF["min_cells_pseudobulk"])
LFC, FDR, MINPCT = RF["consensus"]["abs_log2fc"], RF["consensus"]["fdr"], RF["consensus"]["min_pct_higher_group"]
OUT = K.WORK / "reference_GSE135893"; (OUT / "pb").mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Reference cells from the project object
#
# The object is opened read only (backed). The cells with a GSE135893 author label are read with their raw counts (layer `counts`); `Sample_Name`, `Diagnosis` and `celltype` below are the
# GSE135893 labels `sampleName`, `meta_Diagnosis` and `cta_author_GSE135893`. The cache holds the four fibroblast states plus smooth muscle and mesothelial cells (`GSE135893_reference_cells.h5ad`, used by chapter 04);
# per-cell-type detection and mean expression of every gene in these and in the macrophage and AT2 types are written to `GSE135893_celltype_gene_summary.csv.gz` (used in chapter 02 to compare with the discovery cohorts, including PLIN2 in macrophages and AT2 cells).

# %%
CACHE = OUT / "GSE135893_reference_cells.h5ad"; SUMM = OUT / "GSE135893_celltype_gene_summary.csv.gz"
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, backed="r"); NOTE = object_note(adata, use_gs)
ob_all = adata.obs
n_lab = ob_all[K.REFCOL].notna().sum(); print(f"cells with a {K.REFCOL} label: {n_lab:,}; datasets: {ob_all.loc[ob_all[K.REFCOL].notna(), K.DS].astype(str).value_counts().to_dict()}")
assert set(ob_all.loc[ob_all[K.REFCOL].notna(), K.DS].astype(str)) == {K.VALID}, "author labels exist outside the validation dataset"
if not (CACHE.exists() and SUMM.exists()):
    t = time.time()
    idx = np.where(ob_all[K.REFCOL].isin(RF["summary_types"]).values)[0]          # sorted row positions
    sub = adata[idx].to_memory()
    obs_ = pd.DataFrame({"celltype": sub.obs[K.REFCOL].astype(str).values, "Sample_Name": sub.obs[K.SMP].astype(str).values, "Diagnosis": sub.obs[K.GRP].astype(str).values,
                         "meta_Dataset": sub.obs[K.DS].astype(str).values, "clusterName": sub.obs["clusterName"].astype(str).values}, index=sub.obs_names)
    A = ad.AnnData(sp.csr_matrix(sub.layers[RF["counts_layer"]], dtype=np.float32), obs=obs_, var=pd.DataFrame(index=pd.Index(sub.var_names, name="gene")))
    del sub
    print(f"reference cells read: {A.n_obs:,} x {A.n_vars:,} genes ({time.time() - t:.0f} s)")
    lib = np.asarray(A.X.sum(1)).ravel().clip(1); Xn = sp.diags(1e4 / lib) @ A.X                     # CP10k
    rows = []
    for ct_, ii in A.obs.groupby("celltype").indices.items():
        det = np.asarray((A.X[ii] > 0).mean(0)).ravel(); mcp = np.asarray(Xn[ii].mean(0)).ravel()
        rows.append(pd.DataFrame({"gene": A.var_names, "celltype": ct_, "n_cells": len(ii), "pct_detected": 100 * det, "mean_cp10k": mcp}))
    pd.concat(rows).to_csv(SUMM, index=False, float_format="%.4g")
    A[A.obs.celltype.isin(FIB + ["Smooth Muscle Cells", "Mesothelial Cells"])].copy().write_h5ad(CACHE, compression="gzip")   # workdir cache, not a project object
    del A, Xn
mes = ad.read_h5ad(CACHE)
print(f"reference cells (cache): {mes.n_obs:,} x {mes.n_vars:,} genes; median UMI/cell {np.median(np.asarray(mes.X.sum(1)).ravel()):,.0f} (whole-cell scRNA-seq)")
adata.file.close(); del adata

# %% [markdown]
# ## Population counts per diagnosis and sample
#
# The fibroblast states differ strongly in how many donors contribute; this decides which tests are possible.

# %%
m = mes.obs
def pop_row(g):
    vc = g.Sample_Name.value_counts()
    return pd.Series(dict(cells=len(g), donors=int((vc > 0).sum()), donors_ge10=int((vc >= MINC).sum()),
                          top_donor=vc.index[0], top_donor_share=round(vc.iloc[0] / len(g), 3)))
pop = m.groupby(["celltype", "Diagnosis"]).apply(pop_row).reset_index()
pop_tot = m.groupby("celltype").apply(pop_row).reset_index(); pop_tot.insert(1, "Diagnosis", "all")
pop_all = pd.concat([pop_tot, pop]).sort_values(["celltype", "Diagnosis"]).reset_index(drop=True)
pop_all.to_csv(OUT / "GSE135893_reference_population_counts.csv", index=False)
donor_tab = pd.crosstab([m.Sample_Name, m.Diagnosis], m.celltype)
donor_tab.to_csv(OUT / "GSE135893_reference_cells_per_donor.csv")
for ct_ in ["HAS1 High Fibroblasts", "PLIN2+ Fibroblasts", "Fibroblasts", "Myofibroblasts"]:
    r = pop_tot.set_index("celltype").loc[ct_]
    print(f"{ct_}: {r.cells} cells from {r.donors} donors ({r.donors_ge10} with >= {MINC} cells); largest donor {r.top_donor} = {100 * r.top_donor_share:.0f}% of the cells")
table_show(pop_all, "GSE135893_population_counts", f"GSE135893 reference populations per diagnosis: cells, contributing samples (donors), donors with >= {MINC} cells and the share of the largest donor.")
table_show(donor_tab.reset_index(), "GSE135893_cells_per_donor", "GSE135893 reference cells per sample (Sample_Name = sampleName) and cell type.")

# %%
fig, ax = plt.subplots(figsize=(9, 4.2))
dt = donor_tab[FIB]; dt = dt[dt.sum(1) > 0]
share = dt / dt.sum(0)
lab = [f"{a} ({b})" for a, b in share.index]
sns.heatmap(share.T, cmap="Greys", ax=ax, cbar_kws={"label": "share of the population's cells"}, xticklabels=lab, linewidths=0.2, linecolor="white")
ax.set_xlabel("donor (diagnosis)"); ax.set_ylabel("")
ax.set_title("GSE135893 fibroblast states: contribution of each donor", loc="left", fontsize=11)
plt.setp(ax.get_xticklabels(), rotation=90, fontsize=7)
fig_show(fig, "GSE135893_donor_share_heatmap", "Share of each GSE135893 donor in the four fibroblast states (each row sums to 1). HAS1-high fibroblasts come from a single IPF sample (patient); the share of that sample in the PLIN2+ state is shown in the heatmap and the population table.")

# %% [markdown]
# ## Pseudobulks
#
# Raw UMI counts (layer `counts`) are summed per sample x group. Two designs:
#
# - **PLIN2**: per donor `PLIN2` (PLIN2+ fibroblasts) and `other` (Fibroblasts + Myofibroblasts + HAS1-high), donors with >= 10 cells in both groups (paired).
# - **HAS1**: the single `HAS1` pseudobulk and `other` (Fibroblasts + Myofibroblasts + PLIN2+) of every donor with >= 10 such cells.

# %%
fibc = mes[mes.obs.celltype.isin(FIB)].copy()
X = fibc.X.tocsr(); ob = fibc.obs[["Sample_Name", "Diagnosis", "celltype"]].astype(str)
def pb(keys):
    codes, uniq = pd.factorize(pd.Series(keys)); G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    return (G @ X).tocsr(), list(uniq), np.bincount(codes)
designs = {}
for name, target in [("PLIN2", "PLIN2+ Fibroblasts"), ("HAS1", "HAS1 High Fibroblasts")]:
    grp = np.where(ob.celltype == target, name, "other")
    P_, u, n = pb((ob.Sample_Name + "||" + grp).values)
    cd = pd.DataFrame({"pb_id": [f"{name}::{x}" for x in u], "donor": [x.split("||")[0] for x in u], "group": [x.split("||")[1] for x in u], "n_cells": n})
    cd["Diagnosis"] = ob.drop_duplicates("Sample_Name").set_index("Sample_Name").Diagnosis.reindex(cd.donor).values
    keep = cd.n_cells >= MINC
    if name == "PLIN2":
        both = cd[keep].groupby("donor").group.nunique(); keep &= cd.donor.isin(both[both == 2].index)
    cd = cd[keep].reset_index(drop=True); P_ = P_[np.where(keep)[0]]
    fmm.mmwrite(str(OUT / "pb" / f"{name}_counts.mtx"), P_.T.tocoo()); cd.to_csv(OUT / "pb" / f"{name}_coldata.csv", index=False)
    designs[name] = cd
    print(f"{name}: {len(cd)} pseudobulks; target group donors: {cd[cd.group == name].donor.tolist()}; 'other' pseudobulks: {(cd.group == 'other').sum()}")
pd.Series(fibc.var_names).to_csv(OUT / "pb" / "genes.txt", index=False, header=False)
OUT_str = str(OUT)
table_show(pd.concat(designs, names=["analysis"]).reset_index(level=0), "GSE135893_pseudobulk_design", f"Pseudobulks (donor x group, >= {MINC} cells) used for the edgeR tests.")

# %% [markdown]
# ## edgeR quasi-likelihood tests (R)
#
# `filterByExpr` on the group design, TMM normalisation, `glmQLFit` (robust) and `glmQLFTest`. PLIN2: `~ donor + group` (paired). HAS1: `~ group` with one HAS1 sample: the
# dispersion comes from the between-donor variation of the other fibroblasts, so the test asks whether the HAS1-high profile lies outside that range (donor and state are confounded).

# %%
%%R -i OUT_str
suppressMessages({library(edgeR); library(Matrix)})
dd <- as.character(OUT_str); genes <- readLines(file.path(dd, "pb", "genes.txt"))
for (nm in c("PLIN2", "HAS1")) {
  y <- as(readMM(file.path(dd, "pb", paste0(nm, "_counts.mtx"))), "CsparseMatrix"); rownames(y) <- genes
  cd <- read.csv(file.path(dd, "pb", paste0(nm, "_coldata.csv")), stringsAsFactors = FALSE); colnames(y) <- cd$pb_id
  cd$group <- factor(cd$group, levels = c("other", nm))
  X <- if (nm == "PLIN2") model.matrix(~ factor(donor) + group, data = cd) else model.matrix(~ group, data = cd)
  dge <- DGEList(as.matrix(y)); keep <- filterByExpr(dge, group = cd$group); dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge); dge <- estimateDisp(dge, X, robust = TRUE)
  fit <- glmQLFit(dge, X, robust = TRUE); res <- glmQLFTest(fit, coef = ncol(X))
  tt <- topTags(res, n = Inf, sort.by = "none")$table; tt$gene <- rownames(tt)
  write.csv(tt, file.path(dd, paste0("edgeR_", nm, "_vs_otherFib.csv")), row.names = FALSE)
  cat(nm, ": ", nrow(cd), " pseudobulks, ", sum(keep), " genes tested, FDR < 0.05: ", sum(tt$FDR < 0.05), " (up ", sum(tt$FDR < 0.05 & tt$logFC > 0),
      "), common BCV ", round(sqrt(dge$common.dispersion), 3), "\n", sep = "")
}
cat("edgeR", as.character(packageVersion("edgeR")), "\n")

# %% [markdown]
# ## Cell-level Wilcoxon tests (support)
#
# scanpy `rank_genes_groups` (Wilcoxon, Benjamini-Hochberg) on log-normalised counts (CP10k, log1p): **HAS1-high vs the other fibroblasts of the same donor** (donor effect removed, no replication)
# and **PLIN2+ vs all other fibroblasts** (all donors). Percent of cells with a count in each group is kept for the detection filter.

# %%
sc.pp.normalize_total(fibc, target_sum=1e4); sc.pp.log1p(fibc)
has1_donor = ob[ob.celltype == "HAS1 High Fibroblasts"].Sample_Name.unique().tolist(); assert len(has1_donor) == 1
def wilcox(a, grp, target, label):
    a = a.copy(); a.obs["g"] = pd.Categorical(np.where(grp, target, "rest"))
    sc.tl.rank_genes_groups(a, "g", groups=[target], reference="rest", method="wilcoxon", pts=True, tie_correct=True)
    r = sc.get.rank_genes_groups_df(a, group=target).rename(columns={"names": "gene", "logfoldchanges": "log2FC_w", "pvals_adj": "padj_w", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_rest"})
    r["comparison"] = label; return r
in_d = (ob.Sample_Name == has1_donor[0]).values
w_has1 = wilcox(fibc[in_d], (ob.celltype[in_d] == "HAS1 High Fibroblasts").values, "HAS1", f"HAS1 vs other fibroblasts of donor {has1_donor[0]}")
w_plin2 = wilcox(fibc, (ob.celltype == "PLIN2+ Fibroblasts").values, "PLIN2", "PLIN2+ vs other fibroblasts (all donors)")
w_has1.to_csv(OUT / "wilcoxon_HAS1_within_donor.csv", index=False); w_plin2.to_csv(OUT / "wilcoxon_PLIN2_vs_otherFib.csv", index=False)
print(f"HAS1 within donor {has1_donor[0]}: {int(in_d.sum())} fibroblasts ({ob[in_d].celltype.value_counts().to_dict()}); padj < 0.05 & log2FC > 1: {int(((w_has1.padj_w < 0.05) & (w_has1.log2FC_w > 1)).sum())}")
print(f"PLIN2 cells: padj < 0.05 & log2FC > 1: {int(((w_plin2.padj_w < 0.05) & (w_plin2.log2FC_w > 1)).sum())}")

# %% [markdown]
# ## Consensus reference signatures
#
# A gene enters the reference signature of a state when **edgeR FDR < 0.05 and |log2FC| > 1** and the **Wilcoxon test agrees** (padj < 0.05, log2FC > 0.5 in the same direction)
# and it is detected in **>= 20 %** of the cells of the higher group (for down genes: of the comparison group). Per-state mean CP10k and detection in the reference states are added.
# A **support tier** (`direction_support`) holds genes with a significant cell-level test (|log2FC| > 1, same detection rule) whose edgeR log2FC points the same way (beyond +-0.5) without reaching FDR < 0.05.
# The single-sample HAS1 edgeR test has little power (one HAS1-high pseudobulk; between-donor BCV is high), so it yields no consensus *down* genes; chapter 02 uses the support tier only to fill a set up to 15 genes and flags these genes.

# %%
st = []
for ct_ in FIB + ["Smooth Muscle Cells", "Mesothelial Cells"]:
    idx = mes.obs.celltype.values == ct_; Xc = mes.X[idx]; lib = np.asarray(Xc.sum(1)).ravel()
    st.append(pd.DataFrame({f"ref_pct_{safe(ct_)}": 100 * np.asarray((Xc > 0).mean(0)).ravel(),
                            f"ref_cp10k_{safe(ct_)}": np.asarray((sp.diags(1e4 / lib) @ Xc).mean(0)).ravel()}, index=mes.var_names))
st = pd.concat(st, axis=1)
cons = {}
for nm, w in [("HAS1", w_has1), ("PLIN2", w_plin2)]:
    e = pd.read_csv(OUT / f"edgeR_{nm}_vs_otherFib.csv").set_index("gene")
    t = e[["logFC", "logCPM", "PValue", "FDR"]].join(w.set_index("gene")[["log2FC_w", "padj_w", "pct_in", "pct_rest"]], how="left").join(st, how="left")
    up = (t.FDR < FDR) & (t.logFC > LFC) & (t.padj_w < 0.05) & (t.log2FC_w > 0.5) & (t.pct_in >= MINPCT)
    dn = (t.FDR < FDR) & (t.logFC < -LFC) & (t.padj_w < 0.05) & (t.log2FC_w < -0.5) & (t.pct_rest >= MINPCT)
    t["direction"] = np.select([up, dn], ["up", "down"], "ns")
    # support tier: cell-level test significant (|log2FC| > 1, detection rule) and edgeR in the same direction (log2FC beyond +-0.5) but not significant
    up_s = (t.padj_w < 0.05) & (t.log2FC_w > LFC) & (t.pct_in >= MINPCT) & (t.logFC > 0.5) & ~up
    dn_s = (t.padj_w < 0.05) & (t.log2FC_w < -LFC) & (t.pct_rest >= MINPCT) & (t.logFC < -0.5) & ~dn
    t["direction_support"] = np.select([up_s, dn_s], ["up", "down"], "ns")
    t = t.sort_values("logFC", ascending=False); t.index.name = "gene"
    t.to_csv(OUT / f"reference_DE_{nm}_consensus.csv"); cons[nm] = t
    print(f"{nm}: consensus up {int(up.sum())}, down {int(dn.sum())}; support tier up {int(up_s.sum())}, down {int(dn_s.sum())}; top up: {', '.join(t[up].index[:25])}")
    print(f"      top down: {', '.join(t[dn].sort_values('logFC').index[:20])}")
for nm in cons:
    tt = cons[nm].reset_index(); tt = tt[(tt.direction != "ns") | (tt.direction_support != "ns")]
    table_show(tt.round(3), f"reference_DE_{nm}_consensus", f"GSE135893 consensus {nm} signature genes (edgeR pseudobulk and Wilcoxon agree; FDR < {FDR}, |log2FC| > {LFC}, detected in >= {int(100 * MINPCT)} % of the higher group). " +
               ("Single-donor population: provisional." if nm == "HAS1" else "Paired over the donors with >= 10 PLIN2+ cells."))

# %% [markdown]
# ## HAS1 and PLIN2 across states and donors
#
# Detection of HAS1, HAS2 and PLIN2 per fibroblast state, split into the HAS1-high donor and all other donors: shows whether the two published states are separable outside that donor.

# %%
hp = []
for gname in ["HAS1", "HAS2", "PLIN2", "CD44", "TWIST1"]:
    gi_ = list(fibc.var_names).index(gname); v = fibc.X[:, gi_].toarray().ravel() > 0
    for ct_ in FIB:
        for dn_, sel_ in [(has1_donor[0], ob.Sample_Name.values == has1_donor[0]), ("other donors", ob.Sample_Name.values != has1_donor[0])]:
            s_ = sel_ & (ob.celltype.values == ct_)
            if s_.sum(): hp.append(dict(gene=gname, celltype=ct_, donor=dn_, cells=int(s_.sum()), pct_detected=round(100 * v[s_].mean(), 1)))
hp = pd.DataFrame(hp); hp.to_csv(OUT / "GSE135893_HAS1_PLIN2_by_state_and_donor.csv", index=False)
print(hp.pivot_table(index=["celltype", "donor"], columns="gene", values="pct_detected").to_string())
table_show(hp, "GSE135893_HAS1_PLIN2_by_donor", f"Detection (% cells) of HAS1, HAS2, PLIN2, CD44 and TWIST1 per GSE135893 fibroblast state, in the HAS1-high donor ({has1_donor[0]}) and in all other donors.")

# %% [markdown]
# ## User marker table in the reference
#
# The markers of the analyst's table, shown in the four reference fibroblast states (whole-cell scRNA-seq), as a check that the reference reproduces the published states.

# %%
TABLE = {"HAS1hi": ["LUM", "PDGFRA", "HAS1", "TWIST1", "TWIST2", "CD44", "COL1A1", "CXCL14", "VCAN", "PLIN2"],
         "PLIN2+": ["PPARG", "LPL", "FABP4", "ADIPOQ", "CIDEC", "CIDEA", "ACTA2", "TAGLN"],
         "Myo/CTHRC1": ["MYLK", "CTHRC1", "ASPN", "POSTN", "ADAM12", "TGFB1"]}
gl = [g for v in TABLE.values() for g in v if g in fibc.var_names]
dp = sc.pl.dotplot(fibc, gl, groupby="celltype", show=False, standard_scale="var", cmap="Reds", figsize=(11, 3.2), return_fig=True)
dp.make_figure(); fig = dp.fig
fig_show(fig, "GSE135893_table_markers_dotplot", "User table markers in the GSE135893 fibroblast states (scRNA-seq; dot size = % cells detected, colour = mean log-normalised expression scaled per gene).")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
