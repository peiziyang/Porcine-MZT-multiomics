#!/usr/bin/env python
"""Decompose the F1 instability: does it come from zero handling or from the interval?

The published METH view used gene SPANS and dropped every zero (zeros -> missing ->
gene median). The corrected matrix (methylation_genebody.csv) uses gene BODIES and
keeps real zeros. Two things changed at once, so the 3/44 top-44 overlap cannot be
attributed to either cause.

This script holds the interval fixed (gene body) and toggles only zero handling:
  view "keep0"  : real zeros kept  (correct)
  view "drop0"  : zeros -> NaN -> gene median, then 0.5  (mimics the published bug)
Both refits use the identical RNA view, seed and hyper-parameters. Comparing the two
F1 top-44 sets isolates the effect of dropping zeros.
"""
import os
import numpy as np
import pandas as pd

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
MOFA = f"{BASE}/m4_mofa"
OUT = f"{MOFA}/sensitivity_zero_handling"
os.makedirs(OUT, exist_ok=True)

rna = pd.read_csv(f"{MOFA}/rna_view_for_mofa.csv", index_col=0)
cells, genes = list(rna.index), list(rna.columns)
idmap = pd.read_csv(f"{MOFA}/_recovered_id_map.csv")

gb = pd.read_csv(f"{MOFA}/methylation_genebody.csv", index_col=0)
gb.columns = [c.split("_", 1)[1] if c.startswith("GSM") else c for c in gb.columns]
pair = idmap.set_index("symbol").reindex(genes)["ensembl"]

base = pd.DataFrame(np.nan, index=cells, columns=genes)
for sym, e in pair.dropna().items():
    if e in gb.index:
        base[sym] = gb.loc[e].reindex(cells).values

def impute(df):
    out = df.fillna(df.median(axis=0))
    return out.fillna(0.5)

view_keep = impute(base)
view_drop = impute(base.where(base != 0))   # zeros treated as missing, as in the published pipeline

print("keep0: frac exact zero %.4f | drop0: frac exact zero %.4f"
      % ((view_keep.values == 0).mean(), (view_drop.values == 0).mean()), flush=True)
view_keep.to_csv(f"{OUT}/meth_view_body_keep0.csv")
view_drop.to_csv(f"{OUT}/meth_view_body_drop0.csv")

from mofapy2.run.entry_point import entry_point
import h5py


def fit(meth_df, tag):
    value = np.stack([rna.values, meth_df.values], axis=1).reshape(-1)
    data = pd.DataFrame({
        "sample": np.repeat(cells, 2 * len(genes)),
        "group": ["g1"] * (len(cells) * 2 * len(genes)),
        "view": np.tile(np.repeat(["RNA", "METH"], len(genes)), len(cells)),
        "feature": np.tile(genes, 2 * len(cells)),
        "value": value,
    })
    ent = entry_point()
    ent.set_data_options(scale_views=True)
    ent.set_data_df(data)
    ent.set_model_options(factors=7, spikeslab_weights=True, ard_weights=True, ard_factors=False)
    ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=42)
    ent.build()
    ent.run()
    Z = ent.model.nodes["Z"].getExpectations()["E"]
    fcols = [f"F{i+1}" for i in range(Z.shape[1])]
    pd.DataFrame(Z, index=cells, columns=fcols).to_csv(f"{OUT}/factors_{tag}.csv")
    ent.save(f"{OUT}/model_{tag}.hdf5", save_data=False)
    with h5py.File(f"{OUT}/model_{tag}.hdf5", "r") as f:
        views = [x.decode() if isinstance(x, bytes) else str(x) for x in f["views/views"][()]]
        W = {x: f[f"expectations/W/{x}"][()] for x in views}
        r2_pf = f["variance_explained/r2_per_factor/g1"][()]
    for x in views:
        pd.DataFrame(W[x].T, index=genes, columns=fcols).to_csv(f"{OUT}/weights_{x}_{tag}.csv")
    pd.DataFrame([{"factor": fc, "view": x, "r2_pct": float(r2_pf[vi, fi])}
                  for vi, x in enumerate(views) for fi, fc in enumerate(fcols)]).to_csv(
        f"{OUT}/r2_{tag}.csv", index=False)
    return Z, W, fcols


Zk, Wk, fk = fit(view_keep, "keep0")
print("keep0 done", flush=True)
Zd, Wd, fd = fit(view_drop, "drop0")
print("drop0 done", flush=True)

wo = pd.read_csv(f"{MOFA}/mofa_multiomics_weights_METH_v3.csv", index_col=0)


def compare(tag, W):
    rows = []
    for c in wo.columns:
        a = set(wo[c].abs().nlargest(44).index)
        wv = W["METH"][int(c[1:]) - 1]
        top = set(pd.Series(np.abs(wv), index=genes).nlargest(44).index)
        rows.append(dict(fit=tag, factor=c, overlap_with_published=len(a & top),
                         weight_r=float(np.corrcoef(wo[c].values, wv)[0, 1])))
    return pd.DataFrame(rows)


cmp = pd.concat([compare("keep0", Wk), compare("drop0", Wd)])
k = set(pd.Series(np.abs(Wk["METH"][0]), index=genes).nlargest(44).index)
d = set(pd.Series(np.abs(Wd["METH"][0]), index=genes).nlargest(44).index)
print("\nF1 top44: keep0 vs drop0 overlap = %d/44" % len(k & d), flush=True)
print(cmp.to_string(), flush=True)
cmp.to_csv(f"{OUT}/comparison.csv", index=False)
print("DONE", flush=True)
