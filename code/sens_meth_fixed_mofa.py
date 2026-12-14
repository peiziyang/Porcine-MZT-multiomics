#!/usr/bin/env python
"""Sensitivity MOFA #2: rebuild the METH view from the CORRECT gene-level matrix.

Motivation (P0-2 / P0-3 of the second external review):
  m11_cgmap_to_mofa_v6.py aggregated CG sites with `bedtools map -o mean -null 0`
  and then DROPPED every zero (`float(parts[4]) > 0`), so
      (i)  un-covered sites and (ii) genuinely unmethylated sites
  were merged into one class and replaced by the gene-across-cell median.
  Evidence: methylation_matrix.csv contains no exact zero at all, whereas the
  independently implemented cgmap_to_gene_v2.py matrix
  (methylation_genebody.csv: >=1 read filter, NaN left as missing) contains
  4.15% exact zeros.

This script re-derives the 2,552-gene METH view from methylation_genebody.csv
(missing stays NaN -> median imputation -> 0.5, exactly as the original view),
refits MOFA+ with identical hyper-parameters and seed, and compares r2 and
weights against the published fit.

Inputs
  methylation_genebody.csv                    (34,151 Ensembl x 44 samples)
  _recovered_id_map.csv                       (Ensembl <-> symbol, 2,552 pairs)
  rna_view_for_mofa.csv, meth_view_for_mofa.csv
Outputs (sensitivity_meth_fixed/)
"""
import json
import os
import numpy as np
import pandas as pd

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
MOFA = f"{BASE}/m4_mofa"
OUT = f"{MOFA}/sensitivity_meth_fixed"
os.makedirs(OUT, exist_ok=True)

rna = pd.read_csv(f"{MOFA}/rna_view_for_mofa.csv", index_col=0)
meth_old = pd.read_csv(f"{MOFA}/meth_view_for_mofa.csv", index_col=0)
idmap = pd.read_csv(f"{MOFA}/_recovered_id_map.csv")
cells = list(rna.index)
genes = list(rna.columns)

gb = pd.read_csv(f"{MOFA}/methylation_genebody.csv", index_col=0)
gb.columns = [c.split("_", 1)[1] if c.startswith("GSM") else c for c in gb.columns]
print(f"genebody matrix {gb.shape}", flush=True)

pair = idmap.set_index("symbol").reindex(genes)
missing_sym = pair["ensembl"].isna().sum()
print(f"view genes without Ensembl: {missing_sym}", flush=True)
ens = pair["ensembl"].dropna()
ens_in_gb = [e for e in ens if e in gb.index]
print(f"view genes present in genebody: {len(ens_in_gb)} / {len(ens)}", flush=True)

meth_new = pd.DataFrame(np.nan, index=cells, columns=genes)
for sym, e in ens.items():
    if e in gb.index and sym in meth_new.columns:
        meth_new[sym] = gb.loc[e].reindex(cells).values

# identical imputation rule to the original view
n_before = int(meth_new.isna().sum().sum())
meth_new = meth_new.fillna(meth_new.median(axis=0))
n_after = int(meth_new.isna().sum().sum())
meth_new = meth_new.fillna(0.5)
print(f"NaN before impute {n_before} ({n_before/meth_new.size*100:.2f}%), after {n_after}", flush=True)

v = meth_new.values.astype(float)
print("new METH view: min %.4f max %.4f frac0 %.4f frac1 %.4f"
      % (v.min(), v.max(), (v == 0).mean(), (v == 1).mean()), flush=True)
vo = meth_old.values
print("old METH view: min %.4f max %.4f frac0 %.4f"
      % (vo.min(), vo.max(), (vo == 0).mean()), flush=True)

meth_new.to_csv(f"{OUT}/meth_view_genebody_fixed.csv")

# ---- refit ------------------------------------------------------------
value = np.stack([rna.values, meth_new.values], axis=1).reshape(-1)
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
pd.DataFrame(Z, index=cells, columns=fcols).to_csv(f"{OUT}/factors.csv")
ent.save(f"{OUT}/model.hdf5", save_data=False)

import h5py
with h5py.File(f"{OUT}/model.hdf5", "r") as f:
    views = [x.decode() if isinstance(x, bytes) else str(x) for x in f["views/views"][()]]
    W = {x: f[f"expectations/W/{x}"][()] for x in views}
    r2_pf = f["variance_explained/r2_per_factor/g1"][()]

for x in views:
    pd.DataFrame(W[x].T, index=genes, columns=fcols).to_csv(f"{OUT}/weights_{x}.csv")
r2 = pd.DataFrame([{"factor": fc, "view": x, "r2_pct": float(r2_pf[vi, fi])}
                   for vi, x in enumerate(views) for fi, fc in enumerate(fcols)])
r2.to_csv(f"{OUT}/r2.csv", index=False)

ref = pd.read_csv(f"{MOFA}/mofa_multiomics_r2_per_view_v3.csv")
ref_f = pd.read_csv(f"{MOFA}/mofa_multiomics_factors_v3.csv", index_col=0)
ref_wm = pd.read_csv(f"{MOFA}/mofa_multiomics_weights_METH_v3.csv", index_col=0)
rows = []
for fi, fc in enumerate(fcols):
    row = {"factor": fc}
    for x in views:
        row[f"r2_{x}_orig"] = float(ref[(ref.factor == fc) & (ref.view == x)].r2_pct.iloc[0])
        row[f"r2_{x}_fixed"] = float(r2[(r2.factor == fc) & (r2.view == x)].r2_pct.iloc[0])
    row["score_r"] = float(np.corrcoef(ref_f[fc].values, Z[:, fi])[0, 1])
    if fc in ref_wm.columns:
        row["meth_weight_r"] = float(np.corrcoef(ref_wm[fc].values, W["METH"][fi])[0, 1])
    rows.append(row)
cmp = pd.DataFrame(rows)
cmp.to_csv(f"{OUT}/comparison_meth_fixed.csv", index=False)
print(cmp.to_string(), flush=True)
print("DONE", flush=True)
