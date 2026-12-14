#!/usr/bin/env python
"""Sensitivity MOFA #1: replace ln(count+1) RNA view with ln(CPM+1).

Motivation (P0-5 of the second external review): the RNA view fed to MOFA+ was
ln(raw counts + 1) with NO library-size normalisation, and the 32 GV oocytes
differ 66.6-fold in depth. This script rebuilds the RNA view as ln(CPM+1),
keeps the METH view byte-identical, and refits MOFA+ with the SAME seed and
hyper-parameters, so that any change in variance explained / factor weights is
attributable to normalisation alone.

Inputs
  data/processed/m7_expr_symbol.csv          (symbol x cell, ln(count+1))
  data/processed/m4_mofa/rna_view_for_mofa.csv
  data/processed/m4_mofa/meth_view_for_mofa.csv

Outputs (data/processed/m4_mofa/sensitivity_cpm/)
  rna_view_cpm.csv, factors, weights, r2, selfcheck.json
"""
import json
import os
import numpy as np
import pandas as pd

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
MOFA = f"{BASE}/m4_mofa"
OUT = f"{MOFA}/sensitivity_cpm"
os.makedirs(OUT, exist_ok=True)

rna_ref = pd.read_csv(f"{MOFA}/rna_view_for_mofa.csv", index_col=0)
meth = pd.read_csv(f"{MOFA}/meth_view_for_mofa.csv", index_col=0)
cells = list(rna_ref.index)
genes = list(rna_ref.columns)

# ---- rebuild RNA view as ln(CPM+1) -------------------------------------
expr_log = pd.read_csv(f"{BASE}/m7_expr_symbol.csv", index_col=0)
print(f"symbol matrix {expr_log.shape}", flush=True)
sub = expr_log.reindex(index=genes, columns=cells)
assert sub.notna().all().all(), "some view genes/cells missing from symbol matrix"

counts = np.expm1(sub.values)          # invert ln(count+1)
lib = counts.sum(axis=0)               # per-cell library size over these genes
cpm = counts / lib * 1e6
rna_cpm = np.log1p(cpm)

# sanity: the round-trip must reproduce the original view exactly
recon = np.log1p(counts)
print("round-trip max |ln(count+1) - view| = %.3e" % np.abs(recon.T - rna_ref.values).max(), flush=True)

rna_mat = rna_cpm.T          # (cells x genes)
rna_df = pd.DataFrame(rna_mat, index=cells, columns=genes)
rna_df.to_csv(f"{OUT}/rna_view_cpm.csv")

# depth diagnostics
print("library size (M): min %.3f max %.3f ratio %.1f"
      % (lib.min() / 1e6, lib.max() / 1e6, lib.max() / lib.min()), flush=True)

# ---- refit MOFA+ with identical settings -------------------------------
value = np.stack([rna_mat, meth.values], axis=1).reshape(-1)
data = pd.DataFrame({
    "sample": np.repeat(cells, 2 * len(genes)),
    "group": ["g1"] * (len(cells) * 2 * len(genes)),
    "view": np.tile(np.repeat(["RNA", "METH"], len(genes)), len(cells)),
    "feature": np.tile(genes, 2 * len(cells)),
    "value": value,
})

from mofapy2.run.entry_point import entry_point

ent = entry_point()
ent.set_data_options(scale_views=True)
ent.set_data_df(data)
ent.set_model_options(factors=7, spikeslab_weights=True, ard_weights=True, ard_factors=False)
ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=42)
ent.build()
ent.run()

Z = ent.model.nodes["Z"].getExpectations()["E"]
fcols = [f"F{i+1}" for i in range(Z.shape[1])]
pd.DataFrame(Z, index=cells, columns=fcols).to_csv(f"{OUT}/factors_cpm.csv")
ent.save(f"{OUT}/model_cpm.hdf5", save_data=False)

import h5py
with h5py.File(f"{OUT}/model_cpm.hdf5", "r") as f:
    views = [v.decode() if isinstance(v, bytes) else str(v) for v in f["views/views"][()]]
    W = {v: f[f"expectations/W/{v}"][()] for v in views}
    r2_pf = f["variance_explained/r2_per_factor/g1"][()]
    r2_tot = f["variance_explained/r2_total/g1"][()]

for v in views:
    pd.DataFrame(W[v].T, index=genes, columns=fcols).to_csv(f"{OUT}/weights_{v}_cpm.csv")

r2 = pd.DataFrame([{"factor": fc, "view": v, "r2_pct": float(r2_pf[vi, fi])}
                   for vi, v in enumerate(views) for fi, fc in enumerate(fcols)])
r2.to_csv(f"{OUT}/r2_cpm.csv", index=False)

# ---- compare with the published (un-normalised) fit --------------------
ref_r2 = pd.read_csv(f"{MOFA}/mofa_multiomics_r2_per_view_v3.csv")
ref_f = pd.read_csv(f"{MOFA}/mofa_multiomics_factors_v3.csv", index_col=0)
ref_wr = pd.read_csv(f"{MOFA}/mofa_multiomics_weights_RNA_v3.csv", index_col=0)

cmp_rows = []
for fc in fcols:
    a = ref_r2[(ref_r2.factor == fc)]
    b = r2[r2.factor == fc]
    row = {"factor": fc}
    for v in views:
        row[f"r2_{v}_orig"] = float(a[a.view == v].r2_pct.iloc[0])
        row[f"r2_{v}_cpm"] = float(b[b.view == v].r2_pct.iloc[0])
    # factor factor-score concordance (sign-agnostic) and weight concordance
    x, y = ref_f[fc].values, Z[:, fcols.index(fc)]
    row["score_r"] = float(np.corrcoef(x, y)[0, 1])
    if fc in ref_wr.columns:
        row["rna_weight_r"] = float(np.corrcoef(ref_wr[fc].values, W["RNA"][fcols.index(fc)])[0, 1])
    cmp_rows.append(row)
cmp = pd.DataFrame(cmp_rows)
cmp.to_csv(f"{OUT}/comparison_cpm_vs_orig.csv", index=False)

# F4 weight-vs-stage trajectory under CPM
meta = pd.read_csv(f"{BASE}/m2_metadata.csv")
print(json.dumps({"r2_total": {v: round(float(x), 2) for v, x in zip(views, r2_tot)},
                  "top_factor_r2": cmp.to_dict("records")}, indent=2), flush=True)
print("DONE", flush=True)
