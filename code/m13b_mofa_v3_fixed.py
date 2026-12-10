#!/usr/bin/env python
"""M13b: MOFA+ multi-omics v3 — FIXES THREE CRITICAL BUGS in m13_mofa_multiomics_v2.py.

Bug 1 (data assembly misalignment): v2 built the long-format `value` column as
  np.concatenate([rna.values.flatten(), meth.values.flatten()])
while `sample`/`view` were laid out per cell ([RNA x g, METH x g]). Because the value
column was concatenated block-wise, only the first cell was aligned; all other cells
received values from the wrong cell (and, for i>=16, from the wrong view entirely).
Fix: interleave values per cell and per view with np.stack([...], axis=1).reshape(-1).

Bug 2 (weight labels swapped): v2 labelled the two weight blocks with a hard-coded
  ["RNA", "METH"][vi]
but mofapy2 orders views alphabetically ('METH','RNA') in the hdf5, so weights were
written to swapped files. Fix: read the view order from the fitted model / hdf5 and
label accordingly.

Bug 3 (variance explained): v2 parsed calculate_variance_explained() through an
ad-hoc dict walk that produced numbers inconsistent with the model's stored
r2_per_factor. Fix: read r2_per_factor / r2_total directly from the model object with
the documented API and write % values per view per factor.

Outputs (data/processed/m4_mofa/):
  mofa_multiomics_factors_v3.csv
  mofa_multiomics_weights_RNA_v3.csv, mofa_multiomics_weights_METH_v3.csv
  mofa_multiomics_r2_per_view_v3.csv
  mofa_multiomics_model_v3.hdf5
  m13b_selfcheck.json

WARNING — this script overwrites the released model and its derived tables.
The training options fix the seed (seed=42), but the variational fit is not
bit-reproducible across machines, BLAS builds or mofapy2 versions. Refitting on
a different machine reproduces the weight vectors at r > 0.999 and recovers
42-43 of the 44 genes in each of the four gene sets, but it does change 1-2
members per set, and it shifts the perturbation P values by up to 0.12. The
tables shipped in this archive are the run the manuscript reports. If you
re-run this script, copy the shipped versions back before running anything
downstream, or you will be analysing a different (if equivalent) solution.
Everything downstream of the fitted model is deterministic and reproduces the
shipped numbers exactly.
"""
import json
import numpy as np
import pandas as pd
import h5py

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed/m4_mofa"

rna = pd.read_csv(f"{BASE}/rna_view_for_mofa.csv", index_col=0)
meth = pd.read_csv(f"{BASE}/meth_view_for_mofa.csv", index_col=0)
assert list(rna.index) == list(meth.index), "sample order differs between views"
assert list(rna.columns) == list(meth.columns), "feature order differs between views"
cells = rna.index.tolist()
genes = rna.columns.tolist()
n, g = len(cells), len(genes)
print(f"cells={n}, genes={g}", flush=True)

# ---- Bug 1 fix: interleave value per (cell, view, gene) ----
value = np.stack([rna.values, meth.values], axis=1).reshape(-1)  # (n, 2, g) -> n*2*g
data = pd.DataFrame({
    "sample": np.repeat(cells, 2 * g),
    "group": ["g1"] * (n * 2 * g),
    "view": np.tile(np.repeat(["RNA", "METH"], g), n),
    "feature": np.tile(genes, 2 * n),
    "value": value,
})

# ---- alignment self-check: row i*2g+j (RNA) must equal rna[i, j] ----
errs = 0
for i in [0, 1, 15, 16, 31]:
    for j in [0, 1, g // 2, g - 1]:
        row = i * 2 * g + j
        if abs(data["value"].iloc[row] - rna.values[i, j]) > 1e-12:
            errs += 1
        row_m = i * 2 * g + g + j
        if abs(data["value"].iloc[row_m] - meth.values[i, j]) > 1e-12:
            errs += 1
print(f"alignment self-check errors: {errs}", flush=True)
assert errs == 0, "value alignment still wrong"

from mofapy2.run.entry_point import entry_point

ent = entry_point()
ent.set_data_options(scale_views=True)
ent.set_data_df(data)
ent.set_model_options(factors=7, spikeslab_weights=True, ard_weights=True,
                      ard_factors=False)
ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=42)
print("building ...", flush=True)
ent.build()
print("training ...", flush=True)
ent.run()
print("trained", flush=True)

Z = ent.model.nodes["Z"].getExpectations()["E"]
factor_cols = [f"F{i+1}" for i in range(Z.shape[1])]
pd.DataFrame(Z, index=cells, columns=factor_cols).to_csv(
    f"{BASE}/mofa_multiomics_factors_v3.csv")

ent.save(f"{BASE}/mofa_multiomics_model_v3.hdf5", save_data=False)

# ---- Bug 2 fix: label weights by the ACTUAL view order stored in the hdf5 ----
with h5py.File(f"{BASE}/mofa_multiomics_model_v3.hdf5", "r") as f:
    views = [v.decode() if isinstance(v, bytes) else str(v) for v in f["views/views"][()]]
    W = {v: f[f"expectations/W/{v}"][()] for v in views}
    r2_pf = f["variance_explained/r2_per_factor/g1"][()]   # (n_views, n_factors)
    r2_tot = f["variance_explained/r2_total/g1"][()]
print("view order in hdf5:", views, flush=True)

for v in views:
    w = W[v]  # (n_factors, n_features)
    pd.DataFrame(w.T, index=genes, columns=factor_cols).to_csv(
        f"{BASE}/mofa_multiomics_weights_{v}_v3.csv")
    print(f"  {v} weights: {w.shape}", flush=True)

rows = []
for vi, v in enumerate(views):
    for fi, fc in enumerate(factor_cols):
        rows.append({"factor": fc, "view": v, "r2_pct": float(r2_pf[vi, fi])})
    print(f"  {v} r2_total = {r2_tot[vi]:.2f}%", flush=True)
pd.DataFrame(rows).to_csv(f"{BASE}/mofa_multiomics_r2_per_view_v3.csv", index=False)

# cross-view weight correlation (correctly labelled)
wr = pd.read_csv(f"{BASE}/mofa_multiomics_weights_RNA_v3.csv", index_col=0)
wm = pd.read_csv(f"{BASE}/mofa_multiomics_weights_METH_v3.csv", index_col=0)
rv = [float(np.corrcoef(wr.iloc[:, i], wm.iloc[:, i])[0, 1]) for i in range(len(factor_cols))]
print("cross-view weight r per factor:", [round(x, 3) for x in rv], flush=True)

selfcheck = {
    "cells": n, "genes": g, "views": views,
    "alignment_errors": errs,
    "r2_per_view": {v: [round(float(x), 2) for x in r2_pf[vi]] for vi, v in enumerate(views)},
    "r2_total": {v: round(float(r2_tot[vi]), 2) for vi, v in enumerate(views)},
    "cross_view_weight_r": [round(x, 4) for x in rv],
}
with open(f"{BASE}/m13b_selfcheck.json", "w") as f:
    json.dump(selfcheck, f, indent=2)
print(json.dumps(selfcheck, indent=2))
