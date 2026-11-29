# title: Data loading and quality control
# %% [markdown]
# # Data loading and quality control
#
# The three GEO datasets are loaded from their count matrices (sample sheet column `path`):
#
# * **GSE136831** (Adams et al. 2020): one combined raw-count matrix of the author-called cells; cells of the 42 included
#   subjects (libraries pooled per subject, as in the legacy design);
# * **GSE135893** (Habermann et al. 2020): one combined matrix; cells of the 21 included patients (libraries = `orig.ident`);
# * **GSE128033** (Morse et al. 2019): per-sample **raw droplet** matrices; cells are called with
#   `DropletUtils::emptyDrops` (lower = 100 UMI, FDR < 0.001).
#
# Genes are matched by symbol (intersection of the three datasets). QC follows the legacy cut-offs of the design file
# for the number of genes per cell (500-10,000); the mitochondrial fraction is filtered per sample at median + 3 MAD (capped
# at 20%; analyst decision, replaces the legacy fixed 5%). Further outliers by 5 median absolute deviations (MAD), as recommended by
# the [single-cell best-practices QC chapter](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html),
# are reported next to them. This chapter always runs on all cells: the geosketch is made after normalisation.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Filter permissively and per sample: thresholds based on median absolute deviations (MAD) adapt to each sample's depth and tissue; fixed cut-offs can remove whole cell types (here: mitochondrial fraction in lung myeloid cells).
# - Re-assess QC after clustering - low-quality cells often form their own clusters.
#
# Further reading: [Quality control](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False    # pre-processing: always all cells (the geosketch is created in chapter 05)
design, samples = setup_chapter("03_load_qc.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, fast_matrix_market as fmm, gzip, time
QC = design["analysis"]["qc"]; CACHE = WORK / "analysis_V2_cache"; CACHE.mkdir(exist_ok=True)
DEV_SAMPLES = ["Control001C", "IPF010I", "VUHD65_Control", "VUILD53_IPF", "SC56NOR", "SC87IPFLOW"]
if DEV: samples = samples[samples.sampleName.isin(DEV_SAMPLES)].reset_index(drop=True)
print(samples.groupby(["meta_Dataset", "sample_group"]).size())

# %% [markdown]
# ## GSE136831

# %%
t0 = time.time()
s136 = samples[samples.meta_Dataset == "GSE136831"]
d136 = Path(s136.path.iloc[0]).parent
cache136 = CACHE / "GSE136831_included_subjects.h5ad"
meta = pd.read_csv(d136 / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt", sep="\t")
meta["sampleName"] = meta.Disease_Identity + meta.Subject_Identity.astype(str)
if cache136.exists():
    a136 = ad.read_h5ad(cache136)
else:   # read the 9.7 GB matrix once; keep the cells of all 42 included subjects (cached for re-runs)
    all_inc = pd.read_csv(REPO / "design" / "IPF578.samples.csv").query("include and meta_Dataset == 'GSE136831'").sampleName
    bc = pd.read_csv(d136 / "GSE136831_AllCells.cellBarcodes.txt", header=None)[0]
    assert (bc.values == meta.CellBarcode_Identity.values).all(), "barcode order differs from metadata"
    genes = pd.read_csv(d136 / "GSE136831_AllCells.GeneIDs.txt", sep="\t")
    keep = np.where(meta.sampleName.isin(all_inc).values)[0]
    X = sp.csc_matrix(fmm.mmread(s136.path.iloc[0]))[:, keep].T.tocsr().astype(np.float32)
    a136 = ad.AnnData(X=X, obs=meta.iloc[keep].set_index("CellBarcode_Identity"),
                      var=pd.DataFrame({"gene_ids": genes.Ensembl_GeneID.values}, index=genes.HGNC_EnsemblAlt_GeneID.values))
    a136.var_names_make_unique(); a136.write_h5ad(cache136)
a136 = a136[a136.obs.sampleName.isin(s136.sampleName)].copy()
a136.obs = pd.DataFrame({"sampleName": a136.obs.sampleName.values, "meta_Library": a136.obs.Library_Identity.values,
                         "barcode": a136.obs_names.values, "cta_author_GSE136831": a136.obs.Manuscript_Identity.values,
                         "cta_author_category": a136.obs.CellType_Category.values}, index=a136.obs_names)
print(f"GSE136831: {a136.n_obs:,} cells x {a136.n_vars:,} genes ({time.time()-t0:.0f} s)")

# %% [markdown]
# ## GSE135893

# %%
s135 = samples[samples.meta_Dataset == "GSE135893"]
d135 = Path(s135.path.iloc[0]).parent
cache135 = CACHE / "GSE135893_all.h5ad"
if cache135.exists():
    a135 = ad.read_h5ad(cache135)
else:
    X = sp.csc_matrix(fmm.mmread(s135.path.iloc[0])).T.tocsr().astype(np.float32)
    bc = pd.read_csv(d135 / "GSE135893_barcodes.tsv.gz", header=None)[0].values
    g = pd.read_csv(d135 / "GSE135893_genes.tsv.gz", header=None, sep="\t")[0].values
    a135 = ad.AnnData(X=X, obs=pd.DataFrame(index=bc), var=pd.DataFrame(index=g)); a135.var_names_make_unique()
    a135.write_h5ad(cache135)
m135 = pd.read_csv(d135 / "GSE135893_IPF_metadata.csv" / "GSE135893_IPF_metadata.csv", index_col=0)
m135["Sample_Name"] = m135.Sample_Name.replace({"VUHD071": "VUHD71"})
lib2pt = m135.drop_duplicates("orig.ident").set_index("orig.ident").Sample_Name
pt2sample = dict(zip(s135.meta_Patient, s135.sampleName))
lib = pd.Series(a135.obs_names.str.split("_").str[0], index=a135.obs_names)
a135.obs["sampleName"] = lib.map(lib2pt).map(pt2sample).values
a135 = a135[a135.obs.sampleName.notna()].copy()
a135.obs["meta_Library"] = a135.obs_names.str.split("_").str[0]
a135.obs["barcode"] = a135.obs_names
a135.obs["cta_author_GSE135893"] = m135.celltype.reindex(a135.obs_names).values
a135.obs["cta_author_category"] = m135.population.reindex(a135.obs_names).values
print(f"GSE135893: {a135.n_obs:,} cells (all barcodes of the included patients' libraries); "
      f"{a135.obs.cta_author_GSE135893.notna().sum():,} with author annotation")

# %% [markdown]
# ## GSE128033: cell calling from raw droplets (emptyDrops)

# %%
s128 = samples[samples.meta_Dataset == "GSE128033"].reset_index(drop=True)
ED_DIR = V2WORK / "emptydrops"; ED_DIR.mkdir(exist_ok=True)
CC = design["analysis"]["cell_calling"]
s128[["sampleName", "path"]].to_csv(ED_DIR / "samples.csv", index=False)
ED_LOWER, ED_FDR = int(CC["lower"]), float(CC["fdr"])

# %%
ED_DIR_str = str(ED_DIR)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i ED_DIR_str -i ED_LOWER -i ED_FDR
suppressMessages({library(DropletUtils); library(Matrix); library(BiocParallel)})
ed_dir <- as.character(ED_DIR_str); s <- read.csv(file.path(ed_dir, "samples.csv"))
ncores <- max(1, min(nrow(s), as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")) - 2))
lp <- .libPaths(); Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
call_one <- function(i, s, lp, ed_dir, ED_LOWER, ED_FDR) {
  .libPaths(lp); suppressMessages({library(DropletUtils); library(Matrix); library(BiocParallel)})
  out <- file.path(ed_dir, paste0(s$sampleName[i], "_cells.csv"))
  if (file.exists(out)) return(out)
  set.seed(42)
  m <- as(readMM(paste0(s$path[i], "_matrix.mtx.gz")), "CsparseMatrix")
  colnames(m) <- read.delim(paste0(s$path[i], "_barcodes.tsv.gz"), header = FALSE)[, 1]
  ed <- emptyDrops(m, lower = ED_LOWER, BPPARAM = SerialParam())
  tot <- Matrix::colSums(m)
  keep <- which(!is.na(ed$FDR) & ed$FDR < ED_FDR)
  write.csv(data.frame(barcode = colnames(m)[keep], total = tot[keep], FDR = ed$FDR[keep]), out, row.names = FALSE)
  br <- barcodeRanks(m, lower = ED_LOWER)
  write.csv(data.frame(rank = br$rank, total = br$total)[br$total > 0, ][seq(1, sum(br$total > 0), by = 5), ],
            file.path(ed_dir, paste0(s$sampleName[i], "_ranks.csv")), row.names = FALSE)
  out
}
res <- bplapply(seq_len(nrow(s)), call_one, s = s, lp = lp, ed_dir = ed_dir, ED_LOWER = ED_LOWER, ED_FDR = ED_FDR,
                BPPARAM = SnowParam(workers = ncores, type = "SOCK"))
cat("emptyDrops done for", nrow(s), "samples; DropletUtils", as.character(packageVersion("DropletUtils")), "\n")

# %%
parts, ed_summary = [], []
for r in s128.itertuples():
    cells = pd.read_csv(ED_DIR / f"{r.sampleName}_cells.csv")
    X = sp.csr_matrix(fmm.mmread(r.path + "_matrix.mtx.gz")).T.tocsr()
    bc = pd.read_csv(r.path + "_barcodes.tsv.gz", header=None)[0].values
    g = pd.read_csv(r.path + "_genes.tsv.gz", header=None, sep="\t")
    idx = pd.Index(bc).get_indexer(cells.barcode)
    a = ad.AnnData(X=X[idx].astype(np.float32), obs=pd.DataFrame({"barcode": cells.barcode.values}, index=cells.barcode.values),
                   var=pd.DataFrame({"gene_ids": g[0].values}, index=g[1].values))
    a.var_names_make_unique(); a.obs["sampleName"] = r.sampleName; a.obs["meta_Library"] = r.sampleName
    parts.append(a); ed_summary.append(dict(sampleName=r.sampleName, droplets=len(bc), cells_called=len(cells),
                                            median_UMI_called=float(cells.total.median())))
a128 = ad.concat(parts, join="inner", merge="same")
ed_summary = pd.DataFrame(ed_summary); print(f"GSE128033: {a128.n_obs:,} called cells"); ed_summary

# %%
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7.5, 5))
cmap = pd.read_csv(ROOT / design["conventions"]["colour_sheet"]).set_index("sampleName").sampleColor
for r in s128.itertuples():
    k = pd.read_csv(ED_DIR / f"{r.sampleName}_ranks.csv")
    ax.plot(k["rank"], k["total"], color=cmap.get(r.sampleName, "#BEBEBE"), lw=1, label=r.sampleName)
ax.set_xscale("log"); ax.set_yscale("log"); ax.axhline(ED_LOWER, ls="dotted", color="#666666")
ax.set_xlabel("barcode rank"); ax.set_ylabel("total UMI"); ax.legend(fontsize=6, ncol=2, frameon=False)
ax.set_title(f"GSE128033 barcode rank plots\nemptyDrops lower = {ED_LOWER} UMI, FDR < {ED_FDR}", loc="left")
show(rn_tables_init())
fig_show(fig, "gse128033_barcode_ranks", f"Barcode rank plots of the GSE128033 raw droplet matrices; the dotted line marks the "
         f"emptyDrops ambient threshold (lower = {ED_LOWER} UMI). Cells were called at FDR < {ED_FDR}.")
table_show(ed_summary, "gse128033_cell_calling", "emptyDrops cell calling per GSE128033 sample: droplets in the raw matrix, "
           "called cells and their median UMI count.")

# %% [markdown]
# ## Merge and harmonise genes

# %%
for a, ds in ((a136, "GSE136831"), (a135, "GSE135893"), (a128, "GSE128033")):
    a.obs["meta_Dataset"] = ds
    a.obs_names = (a.obs["sampleName"].astype(str) + "|" + a.obs["barcode"].astype(str)).values
    a.obs_names_make_unique()
genes = {k: set(a.var_names) for k, a in (("GSE136831", a136), ("GSE135893", a135), ("GSE128033", a128))}
common = sorted(set.intersection(*genes.values()))
gtab = pd.DataFrame([dict(dataset=k, genes=len(v), shared_by_all=len(common)) for k, v in genes.items()])
# genes are already restricted to the shared set; join="outer" keeps all obs columns (author labels exist for 2 datasets only)
adata = ad.concat([a136[:, common], a135[:, common], a128[:, common]], join="outer", merge="first")
assert adata.n_vars == len(common) and "cta_author_GSE136831" in adata.obs and "cta_author_GSE135893" in adata.obs
adata.var["gene_ids"] = a136.var.loc[common, "gene_ids"].values
adata.obs["cell_id"] = adata.obs_names
if DEV:
    adata = adata[adata.obs.groupby("sampleName", observed=True).cumcount().values < 1500].copy()
del a136, a135, a128
adata.X = sp.csr_matrix(adata.X); adata.layers["counts"] = adata.X.copy()
sheet_cols = [c for c in samples.columns if c.startswith("meta_") and c != "meta_Dataset"] + ["sample_group"]
adata.obs = adata.obs.join(samples.set_index("sampleName")[sheet_cols], on="sampleName")
for c in adata.obs.columns:
    if adata.obs[c].dtype == object: adata.obs[c] = adata.obs[c].astype(str).replace("nan", np.nan).astype("category")
add_sample_colors(adata, ROOT / design["conventions"]["colour_sheet"])
print(adata)
table_show(gtab, "gene_harmonisation", f"Genes per dataset (unique symbols) and genes shared by all three datasets "
           f"({len(common):,}), which are kept.")

# %% [markdown]
# ## QC metrics

# %%
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"] = adata.var_names.str.contains(r"^HB[^(PES)]", regex=True)
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True)
def mad_out(x, n):
    return np.abs(x - np.median(x)) > n * np.median(np.abs(x - np.median(x)))
nmad = int(QC["report_mad_outliers"])
adata.obs["qc_mad_outlier"] = (adata.obs.groupby("sampleName", observed=True)[["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_in_top_20_genes"]]
                               .transform(lambda x: mad_out(x.values, nmad)).any(axis=1))
lim = samples.set_index("sampleName")[["min_genes", "max_genes", "max_pct_mt"]].astype(float)
L = lim.reindex(adata.obs.sampleName.astype(str)).set_axis(adata.obs_names)
# mitochondrial fraction: per-sample threshold = median + N MAD, capped at max_pct_mt (analyst decision 2026-11-20)
MT_NMAD = float(QC["mt_nmad"])
def mt_thr(x):
    med = np.median(x); return min(med + MT_NMAD * np.median(np.abs(x - med)), float(QC["max_pct_mt"]))
thr = adata.obs.groupby("sampleName", observed=True).pct_counts_mt.agg(lambda x: mt_thr(x.values)).rename("mt_threshold")
adata.obs["qc_mt_threshold"] = adata.obs.sampleName.astype(str).map(thr).values
adata.obs["qc_pass"] = ((adata.obs.n_genes_by_counts > L.min_genes) & (adata.obs.n_genes_by_counts < L.max_genes)
                        & (adata.obs.pct_counts_mt <= adata.obs.qc_mt_threshold))
print(f"QC pass: {adata.obs.qc_pass.sum():,} / {adata.n_obs:,}; MAD outliers: {adata.obs.qc_mad_outlier.sum():,} "
      f"(of which {(adata.obs.qc_mad_outlier & adata.obs.qc_pass).sum():,} pass the fixed cut-offs)")

# %%
import seaborn as sns
order = samples.sampleName.tolist(); pal = dict(zip(samples.sampleName, adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.reindex(samples.sampleName)))
fig, axes = plt.subplots(3, 1, figsize=(max(10, 0.22 * len(order)), 10), sharex=True)
for ax, (col, lab, cut) in zip(axes, [("n_genes_by_counts", "genes per cell", None), ("total_counts", "UMI per cell", None),
                                      ("pct_counts_mt", "% mitochondrial", None)]):
    sns.violinplot(data=adata.obs, x="sampleName", y=col, order=order, hue="sampleName", palette=pal, ax=ax, density_norm="width",
                   inner=None, linewidth=0.3, cut=0, legend=False)
    ax.set_ylabel(lab); ax.set_xlabel("")
    if col != "pct_counts_mt": ax.set_yscale("log")
axes[0].axhline(float(QC["min_genes"]), ls="dashed", color="#666666"); axes[0].axhline(float(QC["max_genes"]), ls="dashed", color="#666666")
axes[2].axhline(float(QC["max_pct_mt"]), ls="dashed", color="#666666")
axes[2].scatter(range(len(order)), thr.reindex(order).values, marker="_", s=60, color="black", zorder=5)
axes[2].tick_params(axis="x", rotation=90, labelsize=6)
axes[0].set_title("QC metrics per sample before filtering", loc="left")
fig_show(fig, "qc_violins_per_sample", f"QC metrics per sample before filtering (all loaded cells). Dashed lines: design "
         f"cut-offs (genes {QC['min_genes']}-{QC['max_genes']}; mitochondrial cap {QC['max_pct_mt']}%); black ticks: per-sample mitochondrial "
         f"threshold (median + {QC['mt_nmad']} MAD, capped at {QC['max_pct_mt']}%).")

# %%
items = []
for ds in ["GSE136831", "GSE135893", "GSE128033"]:
    o = adata.obs[adata.obs.meta_Dataset == ds]
    if not len(o): continue
    fig, ax = plt.subplots(figsize=(6.5, 5))
    s_ = ax.scatter(o.total_counts, o.n_genes_by_counts, c=o.pct_counts_mt.clip(upper=20), s=1, cmap="viridis", rasterized=True)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("UMI per cell"); ax.set_ylabel("genes per cell")
    plt.colorbar(s_, ax=ax, label="% mitochondrial (capped at 20)")
    ax.set_title(f"{ds}: UMI vs genes", loc="left"); base = f"qc_scatter_{ds}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=ds, base=base, text=f"{ds}: genes vs UMI per cell, coloured by mitochondrial fraction (all loaded cells)."))
show(rn_dropdown_figures("qc_scatter", items, prompt="Select dataset:"))

# %% [markdown]
# ## Filtering

# %%
before = adata.obs.groupby("sampleName", observed=True).size().rename("cells_loaded")
adata = adata[adata.obs.qc_pass].copy()
sc.pp.filter_genes(adata, min_cells=int(QC["min_cells_per_gene"]))
after = adata.obs.groupby("sampleName", observed=True).size().rename("cells_after_qc")
qtab = pd.concat([before, after], axis=1).fillna(0).astype(int).reset_index()
qtab = samples[["sampleName", "meta_Dataset", "sample_group"]].merge(qtab, on="sampleName", how="left")
qtab["pct_retained"] = (100 * qtab.cells_after_qc / qtab.cells_loaded).round(1)
qtab = qtab.merge(adata.obs.groupby("sampleName", observed=True).agg(median_genes=("n_genes_by_counts", "median"),
                  median_umi=("total_counts", "median"), median_pct_mt=("pct_counts_mt", "median"),
                  mad_outliers_kept=("qc_mad_outlier", "sum"), mt_threshold=("qc_mt_threshold", "first")).reset_index(), on="sampleName", how="left")
table_show(qtab, "qc_cells_per_sample", "Cells per sample before and after QC filtering, with median QC metrics of the retained "
           f"cells and the number of retained cells flagged as {nmad}-MAD outliers (reported, not removed).")
print(f"after QC: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
adata.uns["qc_parameters"] = json.dumps(dict(QC, cell_calling=CC, genes_shared=len(common)))
adata.write_h5ad(V2WORK / "03_qc.h5ad")
