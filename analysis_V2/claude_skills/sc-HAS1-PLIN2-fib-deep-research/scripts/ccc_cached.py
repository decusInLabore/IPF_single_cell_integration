#!/usr/bin/env python3
"""ccc_cached.py - restart-proof compute steps of the cell-cell communication chapter of sc-HAS1-PLIN2-fib-deep-research.

  by-sample   per-sample LIANA consensus scores (equivalent to li.mt.rank_aggregate.by_sample: one rank_aggregate per sample,
              n_perms = None, return_all_lrs = True), parallel over samples, cached per sample in <workdir>/by_sample_parts/,
              combined into <workdir>/liana_by_sample.csv.gz
  tensor      Tensor-cell2cell from liana_by_sample.csv.gz: tensor cached as tensor_object.pkl; elbow = one non-negative CP run per
              rank, each rank cached in tensor_elbow_errors.json; rank by kneed knee (fallback maximum curvature); final
              factorisation cached in tensor_factors.pkl. Nothing that exists is recomputed.

Both steps are meant to run as Slurm jobs on the cluster (the book chapter calls them with subprocess when a cache is missing):
  python ccc_cached.py by-sample --object IPF578_full.h5ad --workdir <ccc dir> --column cta_... --sample-key sampleName \
         --datasets GSE136831,GSE128033 --dataset-col meta_Dataset --liana-skill <dir of sc-cell-cell-communication-liana> --workers 16
  python ccc_cached.py tensor    --object ... (same) --force-cell-types HAS1prog_high_Fibroblast,PLIN2pos_Fibroblast
"""
import argparse, json, os, pickle, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

A_ = None; RES_ = None; ARGS_ = None


def resource(custom_pairs):
    import liana as li
    res = li.rs.select_resource("consensus")
    if custom_pairs:
        cp = pd.DataFrame([p.split("-") for p in custom_pairs], columns=["ligand", "receptor"])
        res = pd.concat([res, cp]).drop_duplicates().reset_index(drop=True)
    return res


def _init(args):
    global A_, RES_, ARGS_
    ARGS_ = args; A_ = ad.read_h5ad(args.object, backed="r"); RES_ = resource(args.custom_pairs.split(",") if args.custom_pairs else [])


def _run(s):
    import liana as li
    parts = Path(ARGS_.workdir) / "by_sample_parts"; f = parts / f"{s}.csv.gz"
    if f.exists(): return s, 0.0
    t = time.time()
    sub = A_[(A_.obs[ARGS_.sample_key].astype(str) == s).values].to_memory()
    sub.obs[ARGS_.column] = sub.obs[ARGS_.column].astype(str).astype("category")
    li.mt.rank_aggregate(sub, groupby=ARGS_.column, resource=RES_, expr_prop=ARGS_.expr_prop, min_cells=ARGS_.min_cells, use_raw=False,
                         layer=ARGS_.layer, n_perms=None, return_all_lrs=True, verbose=False)
    r = sub.uns["liana_res"]; r.insert(0, ARGS_.sample_key, s)
    tmp = f.with_suffix(".tmp.gz"); r.to_csv(tmp, index=False); os.replace(tmp, f)
    return s, time.time() - t


def samples_in_scope(args):
    obs = ad.read_h5ad(args.object, backed="r").obs
    if args.datasets: obs = obs[obs[args.dataset_col].astype(str).isin(args.datasets.split(","))]
    return sorted(obs[args.sample_key].astype(str).unique())


def by_sample(args):
    wd = Path(args.workdir); (wd / "by_sample_parts").mkdir(parents=True, exist_ok=True)
    out = wd / "liana_by_sample.csv.gz"
    if out.exists(): print("exists, nothing to do:", out); return
    samples = samples_in_scope(args); t0 = time.time()
    with Pool(args.workers, initializer=_init, initargs=(args,)) as p:
        for s, dt in p.imap_unordered(_run, samples): print(f"{s} {dt:.0f} s", flush=True)
    pd.concat([pd.read_csv(wd / "by_sample_parts" / f"{s}.csv.gz") for s in samples], ignore_index=True).to_csv(out, index=False)
    print(f"done {len(samples)} samples in {(time.time() - t0) / 60:.1f} min", flush=True)


def tensor(args):
    sys.path.insert(0, str(Path(args.liana_skill) / "scripts")); import ccc_liana as cc
    import liana as li
    from cell2cell.tensor.factorization import _compute_tensor_factorization, _compute_norm_error
    wd = Path(args.workdir); t0 = time.time()
    P = cc.load_params(Path(args.liana_skill) / "params.yaml", "ccc")
    P.update(groupby=args.column, sample_key=args.sample_key, min_cells=args.min_cells, tensor_upper_rank=args.upper_rank, tensor_runs=args.runs,
             tensor_min_sample_frac=args.min_sample_frac)
    ft = wd / "tensor_object.pkl"
    if ft.exists():
        tens = pickle.load(open(ft, "rb"))
    else:
        obs = ad.read_h5ad(args.object, backed="r").obs
        obs = obs[obs[args.sample_key].astype(str).isin(samples_in_scope(args))]
        tct, frac = cc.tensor_celltypes(obs, P); force = [c for c in args.force_cell_types.split(",") if c]
        TCT = list(dict.fromkeys(tct + force)); frac.to_csv(wd / "tensor_celltype_sample_fraction.csv")
        bs = pd.read_csv(wd / "liana_by_sample.csv.gz", usecols=[args.sample_key, "source", "target", "ligand_complex", "receptor_complex", "magnitude_rank"])
        bs = bs[bs.source.isin(TCT) & bs.target.isin(TCT)]
        print(f"tensor cell types {len(TCT)} (forced in {force}); rows {len(bs):,}", flush=True)
        tens = li.multi.to_tensor_c2c(liana_res=bs, sample_key=args.sample_key, score_key=P["tensor_score"], how=P["tensor_how"])
        tmp = ft.with_suffix(".tmp"); pickle.dump(tens, open(tmp, "wb")); tmp.rename(ft)
        print(f"tensor built {tens.tensor.shape} in {(time.time() - t0) / 60:.1f} min", flush=True)
    fe = wd / "tensor_elbow_errors.json"; err = json.load(open(fe)) if fe.exists() else {}
    for r in range(1, args.upper_rank + 1):
        if str(r) in err: continue
        t = time.time()
        tl, errs = _compute_tensor_factorization(tensor=tens.tensor, rank=r, tf_type="non_negative_cp", init="random", random_state=0, mask=tens.mask,
                                                 verbose=False, return_errors=True)
        err[str(r)] = float(_compute_norm_error(tens.tensor, tl, tens.mask)) if tens.mask is not None else float(np.asarray(errs[-1]))
        json.dump(err, open(fe, "w")); print(f"rank {r}: error {err[str(r)]:.4f} ({time.time() - t:.0f} s)", flush=True)
    ff = wd / "tensor_factors.pkl"
    if ff.exists(): print("exists, nothing to do:", ff); return
    E = np.array([err[str(r)] for r in range(1, args.upper_rank + 1)]); ranks = np.arange(1, len(E) + 1)
    try:
        from kneed import KneeLocator
        rank = KneeLocator(ranks, E, curve="convex", direction="decreasing").knee; rule = "kneed knee"
    except Exception:
        rank = None
    if rank is None:
        rank = int(ranks[1:-1][np.argmax(np.diff(E, 2))]); rule = "maximum curvature (no knee)"
    rank = int(rank); print(f"selected rank {rank} ({rule})", flush=True)
    t = time.time(); F = cc.factorise(tens, rank, args.runs)
    pd.to_pickle(dict(rank=rank, err=E, rule=rule, F=F, shape=tens.tensor.shape), ff)
    print(f"factorised rank {rank} x {args.runs} runs in {(time.time() - t) / 60:.1f} min; total {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["by-sample", "tensor"])
    ap.add_argument("--object", required=True); ap.add_argument("--workdir", required=True); ap.add_argument("--column", required=True)
    ap.add_argument("--sample-key", default="sampleName"); ap.add_argument("--dataset-col", default="meta_Dataset"); ap.add_argument("--datasets", default="")
    ap.add_argument("--liana-skill", required=True, help="folder of the sc-cell-cell-communication-liana skill (scripts/ccc_liana.py, params.yaml)")
    ap.add_argument("--custom-pairs", default="HAS1-CD44,HAS1-HMMR,HAS3-CD44,HAS3-HMMR"); ap.add_argument("--layer", default="lognorm")
    ap.add_argument("--expr-prop", type=float, default=0.1); ap.add_argument("--min-cells", type=int, default=5); ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--force-cell-types", default=""); ap.add_argument("--upper-rank", type=int, default=10); ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--min-sample-frac", type=float, default=0.5)
    a = ap.parse_args(); Path(a.workdir).mkdir(parents=True, exist_ok=True)
    by_sample(a) if a.step == "by-sample" else tensor(a)
