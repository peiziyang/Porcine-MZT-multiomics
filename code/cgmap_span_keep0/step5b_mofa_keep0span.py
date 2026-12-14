#!/usr/bin/env python
"""Re-fit MOFA+ with the corrected (gene-span + keep-true-zero) methylation view.

Mirrors m13b_mofa_v3_fixed.py exactly (factors=7, spikeslab_weights=True,
ard_weights=True, ard_factors=False, iter=1000, convergence_mode=medium,
seed=42, scale_views=True) so that the only thing that changes is the METH view.

Inputs
  RNA  : m4_mofa/rna_view_for_mofa.csv          (32 cells x 2552 genes, unchanged)
  METH : keep0_submatrix_2552x32.csv            (gene_id, gene_name, 32 samples)

Outputs -> ./out/
  weights_RNA_keep0span.csv, weights_METH_keep0span.csv
  factors_keep0span.csv, r2_per_view_keep0span.csv, selfcheck.json
"""
import json
import os

import h5py
import numpy as np
import pandas as pd

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed/m4_mofa"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)


def _resolve(name):
    """Locate an input in either layout: beside this script (author's analysis workspace) or
    in the archive's processed/m4_mofa/cgmap_span_keep0/ directory."""
    for cand in (os.path.join(HERE, name),
                 os.path.join(HERE, "..", "..", "processed", "m4_mofa", "cgmap_span_keep0", name)):
        if os.path.exists(cand):
            return cand
    raise FileNotFoundError(f"{name}: not found beside the script or in the archive")

rna = pd.read_csv(f"{BASE}/rna_view_for_mofa.csv", index_col=0)          # cells x genes
pub = pd.read_csv(f"{BASE}/meth_view_for_mofa.csv", index_col=0)         # cells x genes

raw = pd.read_csv(_resolve("keep0_submatrix_2552x32.csv"))
raw.columns = [c.lstrip("\ufeff") for c in raw.columns]
new = raw.set_index("gene_name").drop(columns=[c for c in raw.columns if c == "gene_id"])

# align the corrected METH view to the RNA view's cell and gene order
new = new.loc[list(rna.columns), list(rna.index)].T                      # cells x genes
assert list(new.index) == list(rna.index)
assert list(new.columns) == list(rna.columns)

cells, genes = list(rna.index), list(rna.columns)
n, g = len(cells), len(genes)
print(f"cells={n}, genes={g}", flush=True)
print(f"meth view: NaN={int(new.isna().sum().sum())}, zeros={int((new == 0).sum().sum())}",
      flush=True)

# --- Bug-1 fix preserved from m13b: interleave values per (cell, view, gene) ---
value = np.stack([rna.values, new.values], axis=1).reshape(-1)
data = pd.DataFrame({
    "sample": np.repeat(cells, 2 * g),
    "group": ["g1"] * (n * 2 * g),
    "view": np.tile(np.repeat(["RNA", "METH"], g), n),
    "feature": np.tile(genes, 2 * n),
    "value": value,
})
errs = 0
for i in [0, 1, 15, 16, 31]:
    for j in [0, 1, g // 2, g - 1]:
        if abs(data["value"].iloc[i * 2 * g + j] - rna.values[i, j]) > 1e-12:
            errs += 1
        if abs(data["value"].iloc[i * 2 * g + g + j] - new.values[i, j]) > 1e-12:
            errs += 1
print(f"alignment self-check errors: {errs}", flush=True)
assert errs == 0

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
    os.path.join(OUT, "factors_keep0span.csv"))

h5 = os.path.join(OUT, "model_keep0span.hdf5")
ent.save(h5, save_data=False)

with h5py.File(h5, "r") as f:
    views = [v.decode() if isinstance(v, bytes) else str(v) for v in f["views/views"][()]]
    W = {v: f[f"expectations/W/{v}"][()] for v in views}
    r2_pf = f["variance_explained/r2_per_factor/g1"][()]
    r2_tot = f["variance_explained/r2_total/g1"][()]
print("view order in hdf5:", views, flush=True)

for v in views:
    pd.DataFrame(W[v].T, index=genes, columns=factor_cols).to_csv(
        os.path.join(OUT, f"weights_{v}_keep0span.csv"))

rows = [{"factor": f"F{i+1}", "view": v, "r2_pct": float(r2_pf[vi, i])}
        for vi, v in enumerate(views) for i in range(len(factor_cols))]
pd.DataFrame(rows).to_csv(os.path.join(OUT, "r2_per_view_keep0span.csv"), index=False)

wr = pd.DataFrame(W["RNA"].T, index=genes, columns=factor_cols)
wm = pd.DataFrame(W["METH"].T, index=genes, columns=factor_cols)
rv = [float(np.corrcoef(wr.iloc[:, i], wm.iloc[:, i])[0, 1]) for i in range(len(factor_cols))]

selfcheck = {
    "cells": n, "genes": g, "views": views,
    "alignment_errors": errs,
    "meth_nan": int(new.isna().sum().sum()),
    "meth_zeros": int((new == 0).sum().sum()),
    "r2_per_view": {v: [round(float(x), 2) for x in r2_pf[vi]]
                    for vi, v in enumerate(views)},
    "r2_total": {v: round(float(x), 2) for v, x in zip(views, r2_tot)},
    "cross_view_weight_r": [round(x, 4) for x in rv],
}
with open(os.path.join(OUT, "selfcheck.json"), "w") as f:
    json.dump(selfcheck, f, indent=2)
print(json.dumps(selfcheck, indent=2))
print("\ncross-view weight r:", [round(x, 3) for x in rv], flush=True)
