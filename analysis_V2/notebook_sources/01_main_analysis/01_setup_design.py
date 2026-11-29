# title: Design, samples and patient metadata
# %% [markdown]
# # Design, samples and patient metadata
#
# This chapter loads the design file `design/IPF578.design.yaml`, the sample sheet `design/IPF578.samples.csv`
# (one row per sample, with the patient metadata collected from GEO) and the sample colour sheet. It also shows the
# full source of the project helper functions used in every chapter.
#
# **Changes against the legacy design** (`design/sc.design.file.csv`): the 18 GSE136831 COPD samples were labelled
# `IPF` in the legacy design. They are relabelled `COPD` and excluded (decision 2026-11-20). The legacy sample paths
# pointed to another project and were replaced by the GEO count matrices of projects 564, 575 and 577.

# %% [markdown]
# ## Project helper functions
#
# The cell below contains the complete helper library (`lib/ipf578.py`): the house report helpers (numbering, legends,
# drop-downs, tables), the figure style, the single-cell base functions and the project utilities. Running it writes
# the library file used by all other chapters.

# %%
%%writefile ../lib/ipf578.py
#@@IPF578_LIB@@

# %%
import importlib, ipf578; importlib.reload(ipf578); from ipf578 import *
design, samples = setup_chapter("01_setup_design.ipynb")

# %% [markdown]
# ## Design parameters

# %%
import yaml
flat = pd.DataFrame([(k, json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in __import__("ipf578")._walk(design)
                     if not k.startswith("decisions")], columns=["parameter", "value"])
show(rn_tables_init())
table_show(flat, "design_parameters", "Parameters of the design file <code>IPF578.design.yaml</code> (flattened). "
           "Every analysis chapter records the parameters it actually used.")
table_show(pd.DataFrame(design["decisions"]), "design_decisions", "Analyst decisions recorded in the design file.")

# %% [markdown]
# ## Sample sheet and patient metadata
#
# Patient metadata were collected from the GEO series matrix files, the GEO sample (GSM) records and the author
# supplementary metadata (`data/geo_metadata/`): sex and age (GSE136831 only), tissue and lung region, collection site
# (GSE135893), sequencing instrument, GEO/BioSample/SRA accessions and the libraries pooled per sample. GEO holds no sex
# or age for GSE135893 and GSE128033; sex is inferred from XIST / chrY gene expression in the chapter "Ambient RNA and
# doublets" for all samples.

# %%
sheet_all = pd.read_csv(REPO / "design" / "IPF578.samples.csv")
table_show(sheet_all.drop(columns=["path"]), "sample_sheet",
           f"Sample sheet: {len(sheet_all)} samples of the legacy design, {int(sheet_all['include'].sum())} included "
           "(Control and IPF). Excluded rows carry the reason. Columns <code>meta_*</code> are the patient metadata.")
def _n(x, v): return int((x == v).sum())
summ = (samples.assign(meta_Age=pd.to_numeric(samples["meta_Age"], errors="coerce"))
        .groupby(["meta_Dataset", "sample_group"])
        .agg(n_samples=("sampleName", "size"), female=("meta_Sex", lambda x: _n(x, "F")), male=("meta_Sex", lambda x: _n(x, "M")),
             sex_unknown=("meta_Sex", lambda x: int(x.isna().sum())), median_age=("meta_Age", "median"),
             min_age=("meta_Age", "min"), max_age=("meta_Age", "max"), instruments=("meta_Instrument", lambda x: ", ".join(sorted(set(x.dropna())))))
        .reset_index())
table_show(summ, "cohort_summary", "Cohort summary of the included samples per dataset and sample group (sex and age from GEO).")

# %%
import seaborn as sns, matplotlib.pyplot as plt
cols = pd.read_csv(design["conventions"]["colour_sheet"] if Path(design["conventions"]["colour_sheet"]).is_absolute()
                   else ROOT / design["conventions"]["colour_sheet"])
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
cnt = samples.groupby(["meta_Dataset", "sample_group"]).size().unstack(fill_value=0)
gcol = cols.drop_duplicates("sample_group").set_index("sample_group")["groupColor"]
cnt.plot.bar(ax=axes[0], color=[gcol[c] for c in cnt.columns], edgecolor="none")
axes[0].set_title("Samples per dataset", loc="left"); axes[0].set_xlabel(""); axes[0].set_ylabel("samples"); axes[0].tick_params(axis="x", rotation=0)
age = samples.assign(meta_Age=pd.to_numeric(samples["meta_Age"], errors="coerce")).dropna(subset=["meta_Age"])
sns.stripplot(data=age, x="sample_group", y="meta_Age", hue="meta_Sex", palette={"F": "#C669FF", "M": "#3264B9"}, ax=axes[1], size=6, jitter=0.2)
axes[1].set_title("Age and sex (GSE136831; other datasets: not on GEO)", loc="left"); axes[1].set_xlabel(""); axes[1].set_ylabel("age (years)")
fig_show(fig, "cohort_overview", "Left: number of included samples per dataset and sample group. Right: age and sex of the "
         "GSE136831 donors as reported on GEO (GSE135893 and GSE128033 report neither on GEO).")

# %% [markdown]
# ## Sample colours
#
# Each sample group has one base colour from the Crick palette; every sample is a shade of its group colour
# (`design/sample.name.and.group.colors.csv`).

# %%
cs = cols.merge(samples[["sampleName", "meta_Dataset"]], on="sampleName")
fig, ax = plt.subplots(figsize=(14, 3.2))
for gi, (g, d) in enumerate(cs.groupby("sample_group", sort=False)):
    for i, r in enumerate(d.itertuples()):
        ax.add_patch(plt.Rectangle((i, -gi), 0.95, 0.9, color=r.sampleColor))
    ax.text(-0.5, -gi + 0.45, g, ha="right", va="center", fontsize=10)
ax.set_xlim(-6, cs.groupby("sample_group").size().max() + 1); ax.set_ylim(-len(cs.sample_group.unique()) + 0.8, 1.1)
ax.axis("off"); ax.set_title("Sample colours (shades of the group colour)", loc="left")
fig_show(fig, "sample_colours", "Sample colours: one tile per sample, ordered as in the colour sheet; each group uses shades of "
         "its base colour (Control #3264B9, IPF #C669FF).")
table_show(cs, "sample_colours_table", "Sample and group colours (hex) used in all figures.")
