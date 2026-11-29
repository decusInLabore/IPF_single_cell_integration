#!/usr/bin/env python3
"""scanvi_surgery.py - scVI -> scANVI on a labelled reference, scArches surgery on a query, soft predictions; in a CLEAN python
process (the notebooks pre-load R's libR.so with RTLD_GLOBAL, which makes PyTorch training ~15x slower; see train_scvi.py).
  python scanvi_surgery.py <ref.h5ad> <query.h5ad> <out.csv> <seed>
ref:   X = integer counts, obs batch, label (reference states); query: X = integer counts, obs batch, label = "Unknown"; same var.
"""
import sys, os, time
import pandas as pd, anndata as ad, torch, scvi
ref_p, qry_p, out_p, seed = sys.argv[1:5]
n = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); torch.set_num_threads(n)
scvi.settings.seed = int(seed); scvi.settings.num_threads = n; scvi.settings.dl_num_workers = 0
rq, qq = ad.read_h5ad(ref_p), ad.read_h5ad(qry_p)
t0 = time.time()
scvi.model.SCVI.setup_anndata(rq, batch_key="batch")
vae = scvi.model.SCVI(rq, n_latent=20, n_layers=2, encode_covariates=True, deeply_inject_covariates=False,
                      use_layer_norm="both", use_batch_norm="none")
vae.train(max_epochs=200, early_stopping=True, accelerator="cpu", batch_size=512, enable_progress_bar=False)
lvae = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown", labels_key="label")
lvae.train(max_epochs=50, n_samples_per_label=200, accelerator="cpu", batch_size=512, enable_progress_bar=False)
scvi.model.SCANVI.prepare_query_anndata(qq, lvae)
qm = scvi.model.SCANVI.load_query_data(qq, lvae)
qm.train(max_epochs=100, plan_kwargs=dict(weight_decay=0.0), check_val_every_n_epoch=10, accelerator="cpu", batch_size=512,
         enable_progress_bar=False)
p = qm.predict(soft=True); p.index = qq.obs_names
p.to_csv(out_p, float_format="%.5g")
print(f"SURGERY_OK {len(p)} cells, {time.time() - t0:.0f} s, torch threads {n}", flush=True)
