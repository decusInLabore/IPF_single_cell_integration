"""collect_and_test.py - collect METAFlux per-sample results, test conditions, interaction modes
(skill sc-metaflux-community-flux). Runs on the HPC cluster (default: Crick NEMO) as a job / notebook chapter.

    EX, PW, missing = collect(run_dir, reactions)          # reactions: DataFrame reaction, pathway (Human1 from METAFlux)
    res = test_features(long_df, value="cbrt_mean", feature="exchange", meta=samples_meta, reference="Control")
    modes = interaction_modes(EX[EX.group != "community"], meta, eps=0.001)
Sign convention: exchange flux < 0 = uptake, > 0 = release (cube-root scale).
"""
import pathlib
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def collect(run_dir, reactions):
    run = pathlib.Path(run_dir); samples = pd.read_csv(run / "samples.csv")
    pw = reactions.set_index("reaction").pathway; ex_rows, pw_rows, missing = [], [], []
    for s in samples["sample"]:
        f = run / "samples" / str(s) / "flux_summary.csv.gz"
        if not f.exists(): missing.append(s); continue            # report these (timeouts / failures)
        d = pd.read_csv(f)
        e = d[(d.group == "community") | d.reaction.str.startswith("internal_medium ")].copy()
        e["exchange"] = e.reaction.str.replace(r"^internal_medium ", "", regex=True)
        ex_rows.append(e[["sample", "group", "exchange", "flux_mean", "cbrt_mean", "cbrt_sd"]])
        r = d[(d.group != "community") & ~d.reaction.str.startswith("internal_medium ")].copy()
        r["pathway"] = r.reaction.map(pw)
        r = r[r.pathway.notna() & (r.pathway != "Exchange/demand reactions")]
        pw_rows.append(r.assign(abs_cbrt=r.cbrt_mean.abs()).groupby(["sample", "group", "pathway"], as_index=False)
                       .agg(mean_abs_cbrt=("abs_cbrt", "mean"), n_reactions=("abs_cbrt", "size")))
    EX, PW = pd.concat(ex_rows), pd.concat(pw_rows)
    EX.to_csv(run / "agg_exchange.csv.gz", index=False); PW.to_csv(run / "agg_pathway.csv.gz", index=False)
    print(f"collected {len(samples) - len(missing)} of {len(samples)} samples; missing: {missing}")
    return EX, PW, missing


def _test_one(y, meta, reference):
    d = meta.assign(y=y).dropna()
    if d.diagnosis.nunique() < 2 or len(d) < 6 or d.y.std() == 0: return None
    m = smf.ols(f"y ~ C(diagnosis, Treatment('{reference}')) + C(dataset)", data=d).fit()
    k = [c for c in m.params.index if c.startswith("C(diagnosis")][0]
    g = d.groupby("diagnosis").y.mean()
    return dict(n=len(d), **{f"mean_{i}": v for i, v in g.items()}, effect=m.params[k], t=m.tvalues[k], p=m.pvalues[k])


def test_features(long, value, feature, meta, reference="Control", by=None, padj_cut=0.05):
    """long: sample, [by], feature, value; meta: index sample, columns diagnosis, dataset. BH within each `by` level."""
    out = []
    for key, sub in (long.groupby(by) if by else [(None, long)]):
        wide = sub.pivot_table(index="sample", columns=feature, values=value)
        rr = []
        for f in wide.columns:
            r = _test_one(wide[f], meta.loc[meta.index.intersection(wide.index)], reference)
            if r: rr.append(dict(feature=f, **r))
        rr = pd.DataFrame(rr)
        if len(rr):
            rr["padj"] = multipletests(rr.p, method="fdr_bh")[1]
            if by: rr.insert(0, by, key)
            out.append(rr)
    res = pd.concat(out, ignore_index=True)
    res["direction"] = np.where(res.padj < padj_cut, np.where(res.effect > 0, "higher", "lower"), "n.s.")
    return res


def interaction_modes(cx, meta, eps=0.001):
    """cx: compartment exchange rows (sample, group, exchange, cbrt_mean); per condition mean over samples."""
    avg = cx.merge(meta, left_on="sample", right_index=True).groupby(["diagnosis", "exchange", "group"]).cbrt_mean.mean().reset_index()
    def mode(v):
        up, rel = (v < -eps).sum(), (v > eps).sum()
        if up + rel < 2: return "none"
        if up >= 1 and rel >= 1: return "cooperation"
        return "competition" if up >= 2 else "release"
    modes = avg.groupby(["diagnosis", "exchange"]).cbrt_mean.apply(lambda v: mode(v.values)).unstack("diagnosis").fillna("none")
    return modes[(modes != "none").any(axis=1)]
