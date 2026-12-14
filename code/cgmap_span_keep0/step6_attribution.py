#!/usr/bin/env python
"""Attribute the F1 top-44 turnover to (a) true-zero retention vs (b) residual
boundary disagreement, by refitting MOFA+ on two hybrid methane views that differ
from the published one in ONE respect each.

  H_zero : published matrix, but every entry that the corrected recompute gives as
           an exact 0 is set to 0 (all other entries untouched).
  H_resid: published matrix, but every entry where the recompute differs by >1e-6
           and is not zero is overwritten with the recomputed value.

Identical hyper-parameters to m13b_mofa_v3_fixed.py throughout, so the only moving
part is the METH view.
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

rna = pd.read_csv(f"{BASE}/rna_view_for_mofa.csv", index_col=0)
pub = pd.read_csv(f"{BASE}/meth_view_for_mofa.csv", index_col=0)

raw = pd.read_csv(_resolve("keep0_submatrix_2552x32.csv"))
raw.columns = [c.lstrip("\ufeff") for c in raw.columns]
new = raw.set_index("gene_name").drop(columns=["gene_id"]).loc[list(rna.columns),
                                                              list(rna.index)].T

P = pub.values.copy()
N = new.values
zero_mask = N == 0
diff_mask = np.abs(N - P) > 1e-6
resid_mask = diff_mask & ~zero_mask & ~np.isnan(N)

print(f"entries: total {P.size:,}  true-zero {zero_mask.sum():,}  "
      f"nonzero-residual {resid_mask.sum():,}", flush=True)

variants = {}
v = P.copy(); v[zero_mask] = 0.0
variants["H_zero"] = v
v = P.copy(); v[resid_mask] = N[resid_mask]
variants["H_resid"] = v

cells, genes = list(rna.index), list(rna.columns)
n, g = len(cells), len(genes)
from mofapy2.run.entry_point import entry_point

summary = {}
for tag, M in variants.items():
    X = pd.DataFrame(M, index=cells, columns=genes)
    value = np.stack([rna.values, X.values], axis=1).reshape(-1)
    data = pd.DataFrame({
        "sample": np.repeat(cells, 2 * g),
        "group": ["g1"] * (n * 2 * g),
        "view": np.tile(np.repeat(["RNA", "METH"], g), n),
        "feature": np.tile(genes, 2 * n),
        "value": value,
    })
    ent = entry_point()
    ent.set_data_options(scale_views=True)
    ent.set_data_df(data)
    ent.set_model_options(factors=7, spikeslab_weights=True, ard_weights=True,
                          ard_factors=False)
    ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=42)
    ent.build()
    ent.run()
    h5 = os.path.join(OUT, f"model_{tag}.hdf5")
    ent.save(h5, save_data=False)
    with h5py.File(h5, "r") as f:
        Wm = f["expectations/W/METH"][()].T
        r2 = f["variance_explained/r2_per_factor/g1"][()]  # (views, factors)
        views = [x.decode() if isinstance(x, bytes) else str(x) for x in f["views/views"][()]]
    wm = pd.DataFrame(Wm, index=genes, columns=[f"F{i+1}" for i in range(7)])
    wm.to_csv(os.path.join(OUT, f"weights_METH_{tag}.csv"))
    Z = ent.model.nodes["Z"].getExpectations()["E"]
    pd.DataFrame(Z, index=cells, columns=[f"F{i+1}" for i in range(7)]).to_csv(
        os.path.join(OUT, f"factors_{tag}.csv"))
    mi = views.index("METH")
    pubW = pd.read_csv(f"{BASE}/mofa_multiomics_weights_METH_v3.csv", index_col=0)
    tp = set(pubW["F1"].abs().sort_values(ascending=False).head(44).index)
    tn = set(wm["F1"].abs().sort_values(ascending=False).head(44).index)
    summary[tag] = {
        "F1_r2_METH": round(float(r2[mi, 0]), 2),
        "F1_top44_overlap": len(tp & tn),
        "F1_weight_r": round(float(np.corrcoef(pubW["F1"], wm["F1"])[0, 1]), 4),
    }
    print(f"{tag}: {summary[tag]}", flush=True)

with open(os.path.join(OUT, "attribution.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
