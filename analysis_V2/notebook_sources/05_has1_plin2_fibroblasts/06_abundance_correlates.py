# title: Abundance and correlates of the HAS1 / PLIN2 states
# %% [markdown]
# # Abundance and correlates of the two new fibroblast states
#
# The two new levels of `cta_celltypes_including_HAS1_and_PLIN2_Fibs` (chapter 05; the decision recorded in the design file decides whether they are discrete states or reference-programme states) are counted per **sample**
# (one sample per patient; GSE136831 and GSE128033 only, because the annotation exists in the discovery datasets; 58 samples, 56 with fibroblast-lineage cells; one patient, SC31, has two samples).
# There is no microCT and there are no cores in this project, so the severity read-outs of the single-nucleus run are replaced by composition and donor covariates.
#
# | question | unit | method |
# |---|---|---|
# | abundance IPF vs Control | sample | binomial GLMM `cbind(k, n - k) ~ group + dataset + (1 | sample)` (lme4; the sample term is an observation-level random effect that absorbs over-dispersion), LRT; logit-proportion LM `~ group + dataset`; per-patient Wilcoxon (pooled and within each dataset) |
# | continuous score | sample mean of the null z over the discovery lineage cells | LM `~ group + dataset` |
# | correlates | sample | Spearman and LM `scale(y) ~ scale(x) + dataset`; all samples, all samples adjusted for disease (`+ group`), IPF samples only; BH per response x set x method |
#
# Denominators: fibroblast-lineage cells (`Fibroblast`, `Myofibroblast` and the two new levels) and all cells. Predictors of the correlates: donor covariates (age, sex, dataset, library size, ambient contamination, mitochondrial fraction),
# the lineage fraction, and the logit fraction of every other `clusterName` per sample. All numbers come from the **full object**. Dataset and diagnosis are partly confounded (GSE128033 is IPF-rich), which is why the dataset is in every model.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - The sample (here one per patient) is the unit of compositional analysis; proportions are compositional, so an increase of one population shrinks others.
# - Include the study (dataset) as a covariate when diagnosis and study are partly confounded.
#
# Further reading: [Compositional analysis](https://www.sc-best-practices.org/conditions/compositional/){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False   # full object (analyst decision 2026-11-28)
design, samples = setup_chapter("06_abundance_correlates.ipynb")
from has1_plin2 import *
K = hp_consts(design, V2WORK); show(key_framing(design)); show(rn_tables_init())
GATE = gate_decision(design, required=True)
if GATE == "none": raise RuntimeError("gate decision 'none': there are no new states to characterise; chapters 06-09 are not run")
import time, warnings
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
from plotnine import (ggplot, aes, geom_point, geom_boxplot, geom_smooth, facet_wrap, scale_color_manual, scale_fill_manual, labs, theme, element_text, position_jitter)
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
BASE = K.WORK / ("geosketch" if use_gs else "full"); OUT = BASE / "characterisation"; OUT.mkdir(parents=True, exist_ok=True)
COL, FIB, DS, GRP = K.COL, K.FIB, K.DS, K.GRP
LEV = level_names(design)          # per-state gate decision (mixed: PLIN2 discrete, HAS1 programme)
ZCOL = {"HAS1": "HAS1prog_score_nullz", "PLIN2": "PLIN2prog_score_nullz"}
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
A = ad.read_h5ad(OBJ, backed="r"); ob = A.obs.copy(); NOTE0 = object_note(A, use_gs); A.file.close(); del A
ob = ob[ob[DS].astype(str).isin(K.DISC)].copy()
NOTE = f"full object, discovery datasets {' + '.join(K.DISC)}: {len(ob):,} cells"
ob[COL] = ob[COL].astype(str); ob["is_lin"] = ob.clusterName.astype(str).isin(FIB) | ob[COL].isin(LEV.values())
ob["age"] = age_numeric(ob.meta_Age).values
GROUP_COL = ob.drop_duplicates(GRP).set_index(GRP).groupColor.astype(str).to_dict(); DS_COL = categorical_colors(K.DISC)
print(NOTE, "| new-level cells:", ob[COL].value_counts()[list(LEV.values())].to_dict(), "| samples:", ob.sampleName.nunique(), "| patients:", ob.meta_Patient.nunique())

# %% [markdown]
# ## Per-sample and per-patient abundance tables
# Per sample: cells (all / lineage), state counts and fractions, mean null z over the lineage cells, donor covariates, ambient / depth summaries and the fraction of every `clusterName`.

# %%
g = ob.groupby("sampleName", observed=True); lin = ob[ob.is_lin]
smp = g.agg(meta_Patient=("meta_Patient", "first"), meta_Diagnosis=(GRP, "first"), meta_Dataset=(DS, "first"), age=("age", "first"), sex=("meta_Sex_combined", "first"), n_all=("clusterName", "size"),
            median_total_counts=("total_counts", "median"), median_decontX=("decontX_contamination", "median"), median_pct_mt=("pct_counts_mt", "median"))
smp["n_lin"] = lin.groupby("sampleName", observed=True).size().reindex(smp.index).fillna(0).astype(int)
for s_, lv in LEV.items():
    smp[f"k_{s_}"] = (ob[COL] == lv).groupby(ob.sampleName, observed=True).sum().reindex(smp.index).astype(int)
    smp[f"frac_lin_{s_}"] = smp[f"k_{s_}"] / smp.n_lin.replace(0, np.nan); smp[f"frac_all_{s_}"] = smp[f"k_{s_}"] / smp.n_all
    smp[f"meanz_{s_}"] = lin.groupby("sampleName", observed=True)[ZCOL[s_]].mean().reindex(smp.index)
smp["lineage_fraction"] = smp.n_lin / smp.n_all
CTF = pd.crosstab(ob.sampleName.astype(str), ob.clusterName.astype(str)).reindex(smp.index).fillna(0).astype(int)
for c in CTF.columns: smp[f"n__{c}"] = CTF[c]; smp[f"pct__{c}"] = 100 * CTF[c] / smp.n_all
smp.index.name = "sampleName"; smp = smp.reset_index(); smp.to_csv(OUT / "sample_state_abundance.csv", index=False, float_format="%.6g")
pat = smp.groupby("meta_Patient", observed=True).agg(meta_Diagnosis=("meta_Diagnosis", "first"), meta_Dataset=("meta_Dataset", "first"), n_samples=("sampleName", "size"), n_all=("n_all", "sum"), n_lin=("n_lin", "sum"),
                                      k_HAS1=("k_HAS1", "sum"), k_PLIN2=("k_PLIN2", "sum")).reset_index()
for s_ in LEV:
    pat[f"frac_lin_{s_}"] = pat[f"k_{s_}"] / pat.n_lin.replace(0, np.nan); pat[f"frac_all_{s_}"] = pat[f"k_{s_}"] / pat.n_all
    pat[f"meanz_{s_}"] = lin.groupby("meta_Patient", observed=True)[ZCOL[s_]].mean().reindex(pat.meta_Patient).values
pat.to_csv(OUT / "patient_state_abundance.csv", index=False, float_format="%.6g")
print(f"samples: {len(smp)}, patients: {len(pat)}; samples with < 20 lineage cells: {(smp.n_lin < 20).sum()}")
print(smp.groupby(["meta_Dataset", "meta_Diagnosis"])[["n_lin", "frac_lin_HAS1", "frac_lin_PLIN2", "meanz_HAS1", "meanz_PLIN2"]].median().round(4).to_string())
table_show(smp[["sampleName", "meta_Patient", "meta_Diagnosis", "meta_Dataset", "age", "sex", "n_all", "n_lin", "k_HAS1", "frac_lin_HAS1", "meanz_HAS1", "k_PLIN2", "frac_lin_PLIN2", "meanz_PLIN2"]].round(4),
           "sample_state_abundance", f"Per-sample abundance of the two new states ({NOTE}): cells, lineage cells, state counts and fractions of the lineage, mean null z over the lineage cells. The download (CSV in the workdir) also holds the composition of every cell type.")

# %% [markdown]
# ## Abundance: IPF vs Control (mixed models)

# %%
SMP_CSV = str(OUT / "sample_state_abundance.csv"); OUT_str = str(OUT)

# %%
%%R -i SMP_CSV -i OUT_str
invisible(dyn.load(file.path(R.home("lib"), "libR.so"), local = FALSE))   # embedded R (rpy2): make libR symbols global so minqa/lme4 load
suppressMessages({library(lme4)})
d <- read.csv(SMP_CSV, check.names = FALSE, stringsAsFactors = FALSE)
d$smp <- factor(d$sampleName); d$ds <- factor(d$meta_Dataset); d$group <- factor(d$meta_Diagnosis, levels = c("Control", "IPF"))
res <- list(); add <- function(...) res[[length(res) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
safe_fit <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)
for (s in c("HAS1", "PLIN2")) for (den in c("lin", "all")) {
  dd <- d; dd$k <- dd[[paste0("k_", s)]]; dd$n <- dd[[paste0("n_", den)]]; dd <- dd[dd$n > 0, ]; dd$nk <- dd$n - dd$k; dd$lp <- qlogis((dd$k + 0.5) / (dd$n + 1))
  base <- list(state = s, denominator = ifelse(den == "lin", "fibroblast-lineage cells", "all cells"))
  f1 <- safe_fit(glmer(cbind(k, nk) ~ group + ds + (1 | smp), family = binomial, data = dd, control = ctl))
  f0 <- safe_fit(glmer(cbind(k, nk) ~ ds + (1 | smp), family = binomial, data = dd, control = ctl))
  fd <- safe_fit(glmer(cbind(k, nk) ~ group + (1 | smp), family = binomial, data = dd, control = ctl))
  if (!is.null(f1) && !is.null(f0)) { cf <- summary(f1)$coefficients["groupIPF", 1:3]; lr <- anova(f0, f1)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ group + dataset + (1|sample)", term = "IPF vs Control", estimate = cf[1], se = cf[2], stat = cf[3], p = lr$`Pr(>Chisq)`[2],
                              scale = "log odds ratio", singular = isSingular(f1), n_samples = nrow(dd)))) }
  if (!is.null(f1) && !is.null(fd)) { cf <- summary(f1)$coefficients[grep("^ds", rownames(summary(f1)$coefficients))[1], 1:3]; lr <- anova(fd, f1)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ group + dataset + (1|sample)", term = "dataset (second vs first level)", estimate = cf[1], se = cf[2], stat = cf[3], p = lr$`Pr(>Chisq)`[2],
                              scale = "log odds ratio", singular = isSingular(f1), n_samples = nrow(dd)))) }
  m1 <- lm(lp ~ group + ds, data = dd); cf <- summary(m1)$coefficients["groupIPF", ]
  do.call(add, c(base, list(model = "logit-proportion LM", formula = "logit((k + 0.5) / (n + 1)) ~ group + dataset", term = "IPF vs Control", estimate = cf[1], se = cf[2], stat = cf[3], p = cf[4],
                            scale = "logit difference", singular = NA, n_samples = nrow(dd))))
}
for (s in c("HAS1", "PLIN2")) {
  dd <- d[!is.na(d[[paste0("meanz_", s)]]), ]; dd$y <- dd[[paste0("meanz_", s)]]; m1 <- lm(y ~ group + ds, data = dd); cf <- summary(m1)$coefficients["groupIPF", ]
  do.call(add, list(state = s, denominator = "mean null z (lineage cells)", model = "LM", formula = "mean null z ~ group + dataset", term = "IPF vs Control", estimate = cf[1], se = cf[2], stat = cf[3], p = cf[4],
                    scale = "null-z difference", singular = NA, n_samples = nrow(dd)))
}
AB <- do.call(rbind, res); rownames(AB) <- NULL
write.csv(AB, file.path(OUT_str, "abundance_tests_raw.csv"), row.names = FALSE)
cat("lme4", as.character(packageVersion("lme4")), "| tests:", nrow(AB), "\n")

# %%
AB = pd.read_csv(OUT / "abundance_tests_raw.csv")
wl = []                                                                                  # per-patient Wilcoxon: pooled and within each dataset
for s in LEV:
    for den, col_ in [("fibroblast-lineage cells", f"frac_lin_{s}"), ("all cells", f"frac_all_{s}"), ("mean null z (lineage cells)", f"meanz_{s}")]:
        for dsl in ["pooled"] + K.DISC:
            d_ = pat if dsl == "pooled" else pat[pat.meta_Dataset == dsl]
            a_, b_ = d_.loc[d_.meta_Diagnosis == "IPF", col_].dropna(), d_.loc[d_.meta_Diagnosis == "Control", col_].dropna()
            if len(a_) < 3 or len(b_) < 3: continue
            wl.append(dict(state=s, denominator=den, model="per-patient Wilcoxon", formula=f"patient-level pooled fraction / mean z, {dsl}: IPF ({len(a_)}) vs Control ({len(b_)})", term="IPF vs Control",
                           estimate=a_.median() - b_.median(), p=stats.mannwhitneyu(a_, b_).pvalue, scale="difference of patient medians", n_samples=len(a_) + len(b_)))
AB = pd.concat([AB, pd.DataFrame(wl)], ignore_index=True); AB["padj"] = multipletests(AB.p.fillna(1), method="fdr_bh")[1]
AB.to_csv(OUT / "abundance_tests.csv", index=False, float_format="%.5g")
print(AB[AB.term.isin(["IPF vs Control"])][["state", "denominator", "model", "formula", "estimate", "p", "padj", "singular"]].round(4).to_string(index=False))
table_show(AB.round(5), "abundance_tests", f"Abundance tests per state ({NOTE}): binomial GLMM with dataset covariate and a sample-level random effect (over-dispersion), logit-proportion LM, LM of the sample mean null z, and per-patient Wilcoxon tests (pooled and within each dataset). Estimates on the scale given; p = likelihood-ratio test (GLMM), t test (LM) or Mann-Whitney; BH over the whole table.")

# %%
long = []
for s in LEV:
    for den, col_ in [("% of fibroblast-lineage cells", f"frac_lin_{s}"), ("% of all cells", f"frac_all_{s}")]:
        t_ = smp[["sampleName", "meta_Patient", "meta_Diagnosis", "meta_Dataset", col_]].rename(columns={col_: "value"}); t_["value"] *= 100; t_["panel"] = f"{LEV[s]}\n{den}"; long.append(t_)
PANELS = [f"{LEV[s]}\n{d}" for s in LEV for d in ["% of fibroblast-lineage cells", "% of all cells"]]
L = pd.concat(long); L["panel"] = pd.Categorical(L.panel, PANELS); L["meta_Diagnosis"] = pd.Categorical(L.meta_Diagnosis.astype(str), ["Control", "IPF"])
def pstr(s, den):
    r = AB[(AB.state == s) & (AB.denominator == den) & (AB.model == "binomial GLMM") & (AB.term == "IPF vs Control")]
    return f"GLMM IPF vs Control p = {r.p.iloc[0]:.2g}" if len(r) else "GLMM not fitted"
p = (ggplot(L, aes("meta_Diagnosis", "value")) + geom_boxplot(outlier_shape="", fill="#F2F2F2", color="#666666", width=0.6)
     + geom_point(aes(fill="meta_Dataset"), color="#333333", size=2.2, stroke=0.3, position=position_jitter(width=0.15, height=0, random_state=1))
     + facet_wrap("~panel", scales="free_y", ncol=4) + scale_fill_manual(values=DS_COL)
     + labs(title="State abundance per sample", subtitle=f"{NOTE}; points = samples coloured by dataset", x="", y="% of cells", fill="")
     + theme_crick() + theme(figure_size=(13, 4.2)))
gg_show(p, "abundance_by_group_sample", "Per-sample percentage of the two new states among fibroblast-lineage cells and among all cells, IPF vs Control (points = samples coloured by dataset). "
        f"{LEV['HAS1']} / lineage: {pstr('HAS1', 'fibroblast-lineage cells')}. {LEV['PLIN2']} / lineage: {pstr('PLIN2', 'fibroblast-lineage cells')}. Binomial GLMM with dataset covariate and sample random effect. {NOTE}.", width=13, height=4.2)

# %%
lz = []
for s in LEV:
    t_ = smp[["sampleName", "meta_Diagnosis", "meta_Dataset", f"meanz_{s}"]].rename(columns={f"meanz_{s}": "value"}); t_["panel"] = f"{s} score (sample mean null z, lineage cells)"; lz.append(t_)
LZ = pd.concat(lz); LZ["meta_Diagnosis"] = pd.Categorical(LZ.meta_Diagnosis.astype(str), ["Control", "IPF"])
p = (ggplot(LZ, aes("meta_Diagnosis", "value")) + geom_boxplot(outlier_shape="", fill="#F2F2F2", color="#666666", width=0.6)
     + geom_point(aes(fill="meta_Dataset"), color="#333333", size=2.4, stroke=0.3, position=position_jitter(width=0.15, height=0, random_state=1)) + facet_wrap("~panel", scales="free_y", ncol=2)
     + scale_fill_manual(values=DS_COL) + labs(title="Continuous programme score per sample", subtitle=NOTE, x="", y="mean null z over lineage cells", fill="") + theme_crick() + theme(figure_size=(10, 4.2)))
zs = {s: AB[(AB.state == s) & (AB.model == "LM") & (AB.term == "IPF vs Control")].p.iloc[0] for s in LEV}
gg_show(p, "meanz_by_group_sample", "Sample mean of the detection-aware reference-programme null z over the discovery lineage cells, IPF vs Control (points = samples coloured by dataset). LM with dataset covariate: "
        + "; ".join(f"{s}: p = {zs[s]:.2g}" for s in LEV) + f". {NOTE}.", width=10, height=4.2)

# %% [markdown]
# ## Correlates of appearance
# Responses per sample: fraction of lineage cells in each state (logit, pseudo-count 0.5) and the sample mean null z. Predictors: donor covariates (age, sex, dataset, library size, ambient contamination, mitochondrial fraction), the lineage fraction,
# and the logit fraction of every `clusterName` (types present in >= 10 samples, or >= 8 IPF samples for the IPF-only set). Three models per pair, each with the dataset as covariate: all samples, all samples adjusted for disease (`+ group`, i.e. association beyond IPF vs Control),
# IPF samples only (variation within disease). The disease-adjusted model is omitted where the predictor is collinear with disease (|Pearson r(x, IPF)| > 0.75). The lineage cell types are partly the source populations of the states (compositional coupling).

# %%
CLIN = {"age": "age", "male": "male", f"dataset ({K.DISC[1]} vs {K.DISC[0]})": "ds_second", "log10 median total counts": "log_depth", "median decontX contamination": "median_decontX",
        "median % mito": "median_pct_mt", "lineage fraction": "lineage_fraction", "log10 lineage cells": "log_nlin"}
smp["male"] = (smp.sex.astype(str) == "M").astype(float); smp["ds_second"] = (smp.meta_Dataset == K.DISC[1]).astype(float)
smp["log_depth"] = np.log10(smp.median_total_counts); smp["log_nlin"] = np.log10(smp.n_lin.clip(lower=1))
CTYPES = sorted(CTF.columns)
X = pd.DataFrame({k: smp[v] for k, v in CLIN.items()})
for c in CTYPES: X[c] = np.log((smp[f"n__{c}"] + 0.5) / (smp.n_all - smp[f"n__{c}"] + 0.5))
pres_all = {c: int((smp[f"n__{c}"] > 0).sum()) for c in CTYPES}; pres_ipf = {c: int((smp.loc[smp.meta_Diagnosis == "IPF", f"n__{c}"] > 0).sum()) for c in CTYPES}
Y = pd.DataFrame({f"{s}_frac_lin": np.log((smp[f"k_{s}"] + 0.5) / (smp.n_lin - smp[f"k_{s}"] + 0.5)) for s in LEV})
for s in LEV: Y[f"{s}_meanz"] = smp[f"meanz_{s}"]
COR_IN = pd.concat([smp[["sampleName", "meta_Patient", "meta_Diagnosis", "meta_Dataset"]], Y, X.add_prefix("x__")], axis=1)
COR_CSV = str(OUT / "correlates_input.csv"); COR_IN.to_csv(COR_CSV, index=False, float_format="%.6g")
RESP_LIST = ",".join(Y.columns); DSX = "x__" + [k for k, v in CLIN.items() if v == "ds_second"][0]
PRES = pd.DataFrame({"variable": CTYPES, "samples_present_all": [pres_all[c] for c in CTYPES], "samples_present_IPF": [pres_ipf[c] for c in CTYPES]})
print(f"predictors: {X.shape[1]} ({len(CLIN)} covariates + {len(CTYPES)} cell types); responses: {list(Y.columns)}")

# %%
%%R -i COR_CSV -i OUT_str -i RESP_LIST -i DSX
d <- read.csv(COR_CSV, check.names = FALSE, stringsAsFactors = FALSE); d$ds <- factor(d$meta_Dataset); d$group <- factor(d$meta_Diagnosis, levels = c("Control", "IPF"))
resp <- strsplit(RESP_LIST, ",")[[1]]; xs <- grep("^x__", colnames(d), value = TRUE)
out <- list()
for (r in resp) for (x in xs) for (set in c("all", "all_adj_group", "IPF")) {
  dd <- if (set == "IPF") d[d$group == "IPF", ] else d
  dd <- dd[is.finite(dd[[r]]) & is.finite(dd[[x]]), ]; dd$y <- as.numeric(scale(dd[[r]])); dd$x <- as.numeric(scale(dd[[x]]))
  if (nrow(dd) < 8 || sd(dd[[x]]) == 0) next
  ct <- suppressWarnings(cor.test(dd[[r]], dd[[x]], method = "spearman", exact = FALSE))
  adj <- c(if (x != DSX && nlevels(droplevels(dd$ds)) > 1) "ds", if (set == "all_adj_group") "group")
  fit <- tryCatch({ m <- lm(as.formula(paste("y ~ x", if (length(adj)) paste("+", paste(adj, collapse = " + ")) else "")), data = dd); cf <- summary(m)$coefficients["x", ]; c(cf[1], cf[2], cf[4]) }, error = function(e) c(NA, NA, NA))
  out[[length(out) + 1]] <- data.frame(response = r, variable = sub("^x__", "", x), set = set, n_samples = nrow(dd), spearman_rho = unname(ct$estimate), spearman_p = ct$p.value, lm_beta_std = fit[1], lm_se = fit[2], lm_p = fit[3])
}
CR <- do.call(rbind, out); write.csv(CR, file.path(OUT_str, "correlates_raw.csv"), row.names = FALSE); cat("correlate fits:", nrow(CR), "\n")

# %%
CR = pd.read_csv(OUT / "correlates_raw.csv").merge(PRES, on="variable", how="left")
keep = CR.samples_present_all.isna() | ((CR.set != "IPF") & (CR.samples_present_all >= 10)) | ((CR.set == "IPF") & (CR.samples_present_IPF >= 8))
CR = CR[keep].copy()
RX = {v: abs(pd.to_numeric(X[v], errors="coerce").astype(float).corr((smp.meta_Diagnosis == "IPF").astype(float))) for v in X.columns}
CR["abs_r_x_vs_IPF"] = CR.variable.map(RX); COLLIN = sorted(v for v, r in RX.items() if r > 0.75); print("adjusted model omitted (|r(x, IPF)| > 0.75):", COLLIN)
CR = CR[~((CR.set == "all_adj_group") & (CR.abs_r_x_vs_IPF > 0.75))].copy()
CR["kind"] = np.where(CR.variable.isin(CLIN), "covariate", "cell type (composition)")
for c_ in ["spearman", "lm"]: CR[f"{c_}_padj"] = CR.groupby(["response", "set"])[f"{c_}_p"].transform(lambda p: multipletests(p.fillna(1), method="fdr_bh")[1])
CR["set"] = CR.set.map({"all": "all samples", "all_adj_group": "all samples, adjusted for IPF vs Control", "IPF": "IPF samples only"}); CR = CR.sort_values(["response", "set", "lm_p"])
CR.to_csv(OUT / "correlates_states.csv", index=False, float_format="%.5g")
print(f"{len(CR)} tests kept; FDR < 0.05 (LM): {(CR.lm_padj < 0.05).sum()}, (Spearman): {(CR.spearman_padj < 0.05).sum()}")
for (r_, s_), d_ in CR.groupby(["response", "set"]):
    t_ = d_.nsmallest(6, "lm_p"); print(f"--- {r_} | {s_}: " + "; ".join(f"{v} rho={a:.2f} beta={b:.2f} q={q:.2g}" for v, a, b, q in zip(t_.variable, t_.spearman_rho, t_.lm_beta_std, t_.lm_padj)))
table_show(CR.round(4), "correlates_states", f"Correlates of the per-sample state abundance ({NOTE}): Spearman over samples and LM `scale(y) ~ scale(x) + dataset` (standardised beta) for all samples, all samples adjusted for IPF vs Control, and IPF samples only; BH per response x set and method. Cell-type predictors are logit fractions of all cells.")

# %%
RESP_LAB = {"HAS1_frac_lin": "HAS1 % lineage", "HAS1_meanz": "HAS1 mean z", "PLIN2_frac_lin": "PLIN2 % lineage", "PLIN2_meanz": "PLIN2 mean z"}
SET_LAB = {"all samples": "all", "all samples, adjusted for IPF vs Control": "adj. IPF", "IPF samples only": "IPF only"}
CR["col"] = CR.response.map(RESP_LAB) + " | " + CR.set.map(SET_LAB); cols_order = [f"{RESP_LAB[r]} | {SET_LAB[s]}" for r in RESP_LAB for s in SET_LAB]
H = CR.pivot_table(index="variable", columns="col", values="lm_beta_std").reindex(columns=cols_order); Q = CR.pivot_table(index="variable", columns="col", values="lm_padj").reindex(columns=cols_order)
QS = CR.pivot_table(index="variable", columns="col", values="spearman_padj").reindex(columns=cols_order)
show_rows = list(CLIN) + [v for v in H.index if v not in CLIN and ((Q.loc[v] < 0.1).any() or (QS.loc[v] < 0.05).any())]
show_rows += [v for v in ["Fibroblast", "Myofibroblast", "Aberrant_Basaloid", "Macrophage", "ATII", "ATI", "VE_Peribronchial"] if v in H.index and v not in show_rows]
rest_ = [v for v in H.index if v not in show_rows]; Hs = H.loc[[v for v in show_rows if v in H.index]]; Qs = Q.loc[Hs.index]; QSs = QS.loc[Hs.index]
ann = pd.DataFrame(np.where(Qs < 0.01, "**", np.where(Qs < 0.05, "*", np.where(Qs < 0.1, "+", ""))), index=Hs.index, columns=Hs.columns) + pd.DataFrame(np.where(QSs < 0.05, " s", ""), index=Hs.index, columns=Hs.columns)
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
fig, ax = plt.subplots(figsize=(13, 0.32 * len(Hs) + 2.5))
sns.heatmap(Hs.clip(-1, 1), cmap=cm, vmin=-1, vmax=1, annot=ann, fmt="", annot_kws=dict(fontsize=10, fontweight="bold"), linewidths=0, cbar_kws=dict(label="standardised LM beta", shrink=0.5), ax=ax)
for x_ in [3, 6, 9]: ax.axvline(x_, color="#333333", lw=0.8)
ax.axhline(len(CLIN), color="#333333", lw=0.8); ax.set_xlabel(""); ax.set_ylabel("")
ax.set_title(f"Correlates of state abundance per sample\n{NOTE}; LM with dataset covariate; * FDR < 0.05, ** < 0.01, + < 0.1; s = Spearman FDR < 0.05; blank = not tested", loc="left", fontsize=11)
plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8); plt.setp(ax.get_yticklabels(), fontsize=8)
fig_show(fig, "correlates_heatmap", f"Correlates of the per-sample abundance of the two new states (% of lineage cells, logit) and of the sample mean null z: standardised LM coefficient (dataset covariate) for covariates (top block) and the logit fraction of other cell types (bottom block); columns = all samples, all samples adjusted for IPF vs Control, IPF samples only. Marks: LM FDR ** < 0.01, * < 0.05, + < 0.1; s = Spearman FDR < 0.05; empty = not tested (disease-adjusted model omitted where |r(x, IPF)| > 0.75). Shown: all covariates, every cell type with LM FDR < 0.1 or Spearman FDR < 0.05 in any column and cell types of interest ({len(rest_)} further types in the table). {NOTE}.", dpi=200)

# %%
top = (CR[(CR.response.str.endswith("frac_lin")) & (CR.set == "all samples")].sort_values("lm_p").groupby("response").head(4))
top2 = CR[(CR.response.str.endswith("frac_lin")) & (CR.set == "IPF samples only")].sort_values("lm_p").groupby("response").head(2)
TOP = pd.concat([top, top2]).drop_duplicates(["response", "variable"]); rows = []
for _, r in TOP.iterrows():
    s = r.response.replace("_frac_lin", ""); xv = smp[CLIN[r.variable]] if r.variable in CLIN else smp[f"pct__{r.variable}"]
    rows.append(pd.DataFrame({"x": xv.values, "y": 100 * smp[f"frac_lin_{s}"].values, "meta_Dataset": smp.meta_Dataset.values, "panel": f"{s} vs {r.variable}{'' if r.variable in CLIN else ' (% all cells)'}\nrho {r.spearman_rho:.2f}, LM q {r.lm_padj:.2g} ({r.set}) "}))
SCD = pd.concat(rows); items = []
for k, (pan, d_) in enumerate(SCD.groupby("panel", sort=False), 1):
    p = (ggplot(d_, aes("x", "y")) + geom_smooth(method="lm", se=False, color="#666666", linetype="dashed", size=0.5) + geom_point(aes(fill="meta_Dataset"), color="#333333", size=2.6, stroke=0.3)
         + scale_fill_manual(values=DS_COL) + labs(title=pan.split("\n")[0], subtitle=f"{pan.split(chr(10))[1]}; {NOTE}", x=pan.split("\n")[0].split(" vs ", 1)[1], y="% of lineage cells", fill="") + theme_crick(10) + theme(figure_size=(6.5, 5)))
    base = f"correlates_scatter_{k:02d}_{safe(pan.split(chr(10))[0])}"[:90]; gg_save(p, base, width=6.5, height=5)
    items.append(dict(label=pan.split("\n")[0], base=base, text=f"{pan.split(chr(10))[0]}: per-sample state fraction among lineage cells against the predictor (points = samples coloured by dataset; dashed = OLS guide only). {pan.split(chr(10))[1].strip()}. {NOTE}."))
show(rn_dropdown_figures("correlates_top_scatter", items, prompt="Select correlate:"))
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
