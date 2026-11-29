# title: Ambient RNA and doublets
# %% [markdown]
# # Ambient RNA removal and doublet detection
#
# **Ambient RNA** (new in V2): cell-free mRNA in the droplets adds counts of abundant transcripts (e.g. *SFTPC*, *SCGB1A1*,
# haemoglobin) to unrelated cells. Only GSE128033 provides raw droplets; GSE136831 and GSE135893 provide called cells
# only. **DecontX** (R package celda) estimates the contamination of every cell from its own data (cell clusters), so the
# same method is used for all samples; for GSE128033 the empty droplets are given as the ambient background. The
# decontaminated counts are kept in layer `decontX_counts`; the raw counts stay in layer `counts`.
#
# **Doublets** are called per sample with **scDblFinder** on the decontaminated counts, as recommended by the
# [single-cell best-practices guide](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html#doublet-detection),
# and removed. The R steps receive per-sample count matrices (one way) and return CSV tables and matrices keyed by cell id.
#
# The chapter also **infers donor sex** from *XIST* and chromosome Y genes for every sample (GEO reports sex for
# GSE136831 only).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Ambient RNA correction (SoupX, DecontX, CellBender) removes contaminating transcripts that otherwise appear as marker genes of the wrong cell type.
# - Doublets are best called per sample with scDblFinder and removed before clustering.
#
# Further reading: [Quality control: ambient RNA and doublets](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False    # pre-processing: always all cells
design, samples = setup_chapter("04_ambient_doublets.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, fast_matrix_market as fmm, matplotlib.pyplot as plt, seaborn as sns
adata = ad.read_h5ad(V2WORK / "03_qc.h5ad"); print(adata)
DX = V2WORK / "decontx"; (DX / "in").mkdir(parents=True, exist_ok=True); (DX / "out").mkdir(exist_ok=True)

# %%
# export per-sample raw counts (genes x cells) for R; GSE128033 rows carry the raw droplet path for the background
rows = []
for s, idx in adata.obs.groupby("sampleName", observed=True).indices.items():
    d = DX / "in" / safe(s); d.mkdir(exist_ok=True)
    if not (d / "matrix.mtx").exists():
        fmm.mmwrite(str(d / "matrix.mtx"), sp.csc_matrix(adata.layers["counts"][idx]).T.tocoo())
        pd.Series(adata.obs_names[idx]).to_csv(d / "cells.txt", index=False, header=False)
        pd.Series(adata.var_names).to_csv(d / "genes.txt", index=False, header=False)
    r = samples.set_index("sampleName").loc[s]
    rows.append(dict(sampleName=s, dir=str(d), out=str(DX / "out" / safe(s)),
                     background=(r["path"] if r["type"] == "TenX_raw_droplets" else "")))
pd.DataFrame(rows).to_csv(DX / "samples.csv", index=False); print(len(rows), "samples exported")

# %%
DX_str = str(DX)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i DX_str
suppressMessages({library(celda); library(scDblFinder); library(SingleCellExperiment); library(Matrix); library(BiocParallel)})
dx <- as.character(DX_str); s <- read.csv(file.path(dx, "samples.csv"), stringsAsFactors = FALSE)
s$background[is.na(s$background)] <- ""
ncores <- max(1, min(nrow(s), as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")) - 2))
lp <- .libPaths()
# socket workers with single-threaded BLAS/OpenMP (forked workers x multi-threaded BLAS over-subscribe the node)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
run_one <- function(i, s, lp) {
  .libPaths(lp)
  suppressMessages({library(celda); library(scDblFinder); library(SingleCellExperiment); library(Matrix); library(BiocParallel)})
  out <- s$out[i]; dir.create(out, showWarnings = FALSE)
  if (file.exists(file.path(out, "results.csv"))) return(out)
  set.seed(42)
  x <- as(readMM(file.path(s$dir[i], "matrix.mtx")), "CsparseMatrix")
  rownames(x) <- readLines(file.path(s$dir[i], "genes.txt")); colnames(x) <- readLines(file.path(s$dir[i], "cells.txt"))
  bg <- NULL
  if (nzchar(s$background[i])) {          # GSE128033: empty droplets (5-100 UMI) as ambient background
    raw <- as(readMM(paste0(s$background[i], "_matrix.mtx.gz")), "CsparseMatrix")
    rownames(raw) <- make.unique(read.delim(paste0(s$background[i], "_genes.tsv.gz"), header = FALSE)[, 2])
    colnames(raw) <- paste0(s$sampleName[i], "|", read.delim(paste0(s$background[i], "_barcodes.tsv.gz"), header = FALSE)[, 1])
    tot <- Matrix::colSums(raw)
    bg <- raw[rownames(x), tot >= 5 & tot <= 100 & !(colnames(raw) %in% colnames(x))]
  }
  res <- decontX(x, background = bg, seed = 42, verbose = FALSE)
  dc <- res$decontXcounts
  sce <- SingleCellExperiment(list(counts = round(dc)))
  dbl <- if (ncol(sce) >= 100) {
    sce <- scDblFinder(sce, BPPARAM = SerialParam()); data.frame(scDblFinder_score = sce$scDblFinder.score, scDblFinder_class = sce$scDblFinder.class)
  } else data.frame(scDblFinder_score = NA_real_, scDblFinder_class = "singlet")
  writeMM(as(dc, "CsparseMatrix"), file.path(out, "decontX_counts.mtx"))
  write.csv(data.frame(cell_id = colnames(x), decontX_contamination = res$contamination,
                       decontX_cluster = as.integer(res$z), dbl, background_used = !is.null(bg)),
            file.path(out, "results.csv"), row.names = FALSE)
  out
}
t0 <- Sys.time()
res <- bplapply(seq_len(nrow(s)), function(i, s, lp, f) tryCatch(f(i, s, lp), error = function(e) paste("ERROR", s$sampleName[i], conditionMessage(e))),
                s = s, lp = lp, f = run_one, BPPARAM = SnowParam(workers = ncores, type = "SOCK"))
err <- unlist(res)[grepl("^ERROR", unlist(res))]
if (length(err)) stop(paste(err, collapse = "\n"))
cat("decontX + scDblFinder:", nrow(s), "samples in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; celda",
    as.character(packageVersion("celda")), "scDblFinder", as.character(packageVersion("scDblFinder")), "\n")

# %%
# results back into the AnnData object (CSV keyed by cell id; decontaminated counts as a layer)
s = pd.read_csv(DX / "samples.csv")
res = pd.concat([pd.read_csv(Path(o) / "results.csv") for o in s.out])
res.to_csv(DX / "decontx_scdblfinder_results.csv", index=False)
import_r_results(adata, DX / "decontx_scdblfinder_results.csv", cell_col="cell_id", overwrite=True)
pos = pd.Series(np.arange(adata.n_obs), index=adata.obs_names)
rows_i, mats = [], []
for o in s.out:
    cells = pd.read_csv(Path(o) / "results.csv").cell_id
    m = sp.csr_matrix(fmm.mmread(str(Path(o) / "decontX_counts.mtx"))).T.tocsr().astype(np.float32)
    rows_i.append(pos[cells].values); mats.append(m)
perm = np.concatenate(rows_i); M = sp.vstack(mats).tocsr()
inv = np.empty_like(perm); inv[perm] = np.arange(len(perm))
adata.layers["decontX_counts"] = M[inv]
assert adata.layers["decontX_counts"].shape == adata.shape
print("decontX layer: total counts kept", round(adata.layers["decontX_counts"].sum() / adata.layers["counts"].sum(), 4))

# %% [markdown]
# ## Ambient RNA contamination

# %%
order = samples.sampleName[samples.sampleName.isin(adata.obs.sampleName)].tolist()
pal = adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(order)), 4.5))
sns.boxplot(data=adata.obs, x="sampleName", y="decontX_contamination", order=order, hue="sampleName", palette=pal,
            fliersize=0, linewidth=0.5, ax=ax, legend=False)
ax.tick_params(axis="x", rotation=90, labelsize=6); ax.set_xlabel(""); ax.set_ylabel("estimated contamination fraction")
ax.set_title("DecontX contamination per sample", loc="left")
show(rn_tables_init())
fig_show(fig, "decontx_contamination_per_sample", "Estimated ambient RNA contamination per cell (DecontX), per sample. "
         "GSE128033 samples used their empty droplets as background.")

# %%
markers = [g for g in ["SFTPC", "SFTPB", "SCGB1A1", "SCGB3A2", "HBB", "HBA2", "LYZ", "MGP"] if g in adata.var_names]
imm = adata.obs.cta_author_category.astype(str).isin(["Myeloid", "Lymphoid", "Immune"]).values
rows = []
for g in markers:
    j = adata.var_names.get_loc(g)
    for lay in ("counts", "decontX_counts"):
        x = adata.layers[lay][:, j].toarray().ravel()
        rows.append(dict(gene=g, layer=lay, pct_immune_cells_detected=100 * (x[imm] >= 1).mean(), mean_counts_immune=x[imm].mean()))
mk = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(8, 4))
sns.barplot(data=mk, x="gene", y="pct_immune_cells_detected", hue="layer", palette={"counts": "#BEBEBE", "decontX_counts": "#3264B9"}, ax=ax)
ax.set_ylabel("% of immune cells with >= 1 count"); ax.set_xlabel(""); ax.legend(frameon=False)
ax.set_title(f"Epithelial / erythroid transcripts in immune cells before and after DecontX\n{int(imm.sum()):,} author-annotated immune cells (GSE136831, GSE135893)", loc="left")
fig_show(fig, "decontx_marker_check", "Detection of abundant non-immune transcripts in author-annotated immune cells "
         "(GSE136831 and GSE135893) in the raw counts (grey) and after DecontX (blue). A drop indicates removed ambient RNA.")
table_show(mk, "decontx_marker_check_table", "Values of the marker check figure.")

# %% [markdown]
# ## Doublets

# %%
dsum = (adata.obs.groupby(["sampleName", "meta_Dataset", "sample_group"], observed=True)
        .agg(cells=("scDblFinder_class", "size"), doublets=("scDblFinder_class", lambda x: int((x == "doublet").sum())),
             median_contamination=("decontX_contamination", "median")).reset_index())
dsum["pct_doublets"] = (100 * dsum.doublets / dsum.cells).round(2)
fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(order)), 4))
dd = dsum.set_index("sampleName").reindex(order)
ax.bar(range(len(order)), dd.pct_doublets, color=[pal[s] for s in order])
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=6); ax.set_ylabel("% doublets (scDblFinder)")
ax.set_title("Called doublets per sample", loc="left")
fig_show(fig, "doublets_per_sample", "Percentage of cells called as doublets by scDblFinder per sample (removed before further analysis).")
auth = adata.obs.cta_author_GSE136831.astype(str) if "cta_author_GSE136831" in adata.obs else None
if auth is not None:
    ct = pd.crosstab(adata.obs.scDblFinder_class, auth == "Multiplet")
    print("scDblFinder vs GSE136831 author 'Multiplet' label:\n", ct)
n0 = adata.n_obs; adata = adata[adata.obs.scDblFinder_class != "doublet"].copy()
print(f"removed {n0 - adata.n_obs:,} doublets; {adata.n_obs:,} cells remain")

# %% [markdown]
# ## Inferred donor sex

# %%
ygenes = [g for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"] if g in adata.var_names]
pb = pd.DataFrame({"total": np.asarray(adata.layers["counts"].sum(1)).ravel(), "sampleName": adata.obs.sampleName.values})
pb["XIST"] = adata[:, "XIST"].layers["counts"].toarray().ravel() if "XIST" in adata.var_names else 0
pb["Y"] = np.asarray(adata[:, ygenes].layers["counts"].sum(1)).ravel()
sx = pb.groupby("sampleName").sum()
sx["XIST_cpm"] = 1e6 * sx.XIST / sx.total; sx["chrY_cpm"] = 1e6 * sx.Y / sx.total
sx["sex_score"] = np.log2((sx.chrY_cpm + 1) / (sx.XIST_cpm + 1))
sx["meta_Sex_inferred"] = np.where(sx.sex_score > 0, "M", "F")
sx = sx.join(samples.set_index("sampleName")[["meta_Dataset", "meta_Sex"]]).reset_index()
agree = sx.dropna(subset=["meta_Sex"]); n_ok = int((agree.meta_Sex == agree.meta_Sex_inferred).sum())
fig, ax = plt.subplots(figsize=(6.5, 5))
for ds, mk_ in zip(["GSE136831", "GSE135893", "GSE128033"], ["o", "s", "^"]):
    d = sx[sx.meta_Dataset == ds]
    ax.scatter(np.log10(d.XIST_cpm + 1), np.log10(d.chrY_cpm + 1), marker=mk_, s=30,
               c=d.meta_Sex_inferred.map({"F": "#C669FF", "M": "#3264B9"}), label=ds, edgecolors="#333333", linewidths=0.3)
ax.set_xlabel("log10 (XIST CPM + 1)"); ax.set_ylabel("log10 (chrY genes CPM + 1)"); ax.legend(frameon=False, fontsize=8)
ax.set_title(f"Inferred sex per sample (purple F, blue M)\nagreement with GEO sex (GSE136831): {n_ok}/{len(agree)}", loc="left")
fig_show(fig, "inferred_sex", f"Donor sex inferred from pseudobulk XIST and chromosome Y gene expression ({', '.join(ygenes)}). "
         f"For GSE136831 the inferred sex agrees with GEO for {n_ok} of {len(agree)} samples.")
sx["meta_Sex_combined"] = sx.meta_Sex.fillna(sx.meta_Sex_inferred)
table_show(sx.round(3), "inferred_sex_table", "Pseudobulk XIST / chrY expression, inferred sex and combined sex "
           "(GEO where available, otherwise inferred) per sample.")
adata.obs = adata.obs.drop(columns=[c for c in ["meta_Sex_inferred", "meta_Sex_combined"] if c in adata.obs]).join(
    sx.set_index("sampleName")[["meta_Sex_inferred", "meta_Sex_combined"]], on="sampleName")
for c in ["meta_Sex_inferred", "meta_Sex_combined"]: adata.obs[c] = adata.obs[c].astype("category")
if not DEV:   # record the inferred sex in the sample sheet (design file)
    sheet = pd.read_csv(REPO / "design" / "IPF578.samples.csv")
    sheet = sheet.drop(columns=[c for c in ["meta_Sex_inferred", "meta_Sex_combined"] if c in sheet]).merge(
        sx[["sampleName", "meta_Sex_inferred", "meta_Sex_combined"]], on="sampleName", how="left")
    cols_ = list(sheet.columns); i = cols_.index("meta_Sex") + 1
    cols_ = cols_[:i] + ["meta_Sex_inferred", "meta_Sex_combined"] + [c for c in cols_[i:] if c not in ("meta_Sex_inferred", "meta_Sex_combined")]
    sheet[cols_].to_csv(REPO / "design" / "IPF578.samples.csv", index=False)

# %%
table_show(dsum, "doublets_contamination_table", "Per-sample summary: cells after QC, called doublets and median DecontX contamination.")
adata.write_h5ad(V2WORK / "04_clean.h5ad"); print(adata)
