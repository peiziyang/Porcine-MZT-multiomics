#!/usr/bin/env python
"""Refit the model at three, five, seven and nine factors and report per-view variance.

Why this script exists
----------------------
Methods reports that RNA-view variance explained "increased from 43.2% (three
factors) to 50.3% (five) and 53.6% (seven), with no meaningful further gain at nine
factors (53.7%)". Up to v3.3 no script and no table in the archive produced those
percentages, so they could not be checked. This script recomputes them from the
archived view matrices under the final model specification and writes
`nfactors_variance_sensitivity.csv`.

Specification (copied verbatim from the deposited model's training options)
--------------------------------------------------------------------------
two views, scale_views = True, spike-and-slab weight priors, ARD on weights,
no ARD on factors, 1,000 iterations, convergence mode "medium", seed 42.

Important caveat, also stated in ADDENDUM_v3.4.md
-------------------------------------------------
MOFA+ stochastic variational inference is not bit-reproducible across machines or
library builds even at a fixed seed: weights agree to r > 0.999 and variance
explained typically moves by 0.1-0.2 percentage points. The deposited seven-factor
model gives 53.54% RNA variance; the seven-factor refit here gives 53.65%. Both are
reported so that the manuscript number can be tied to the deposited model while the
refit series stays internally consistent. The ordering, not the last digit, is the
claim: nine factors buy ~0.03 pp over seven, which is why seven factors were kept.

Inputs
------
processed/m4_mofa/rna_view_for_mofa.csv
processed/m4_mofa/meth_view_for_mofa.csv

Output
------
processed/m4_mofa/nfactors_variance_sensitivity.csv
"""
import os

import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
M = os.path.join(ROOT, "processed", "m4_mofa")
DEST = os.path.join(M, "nfactors_variance_sensitivity.csv")

rna = pd.read_csv(os.path.join(M, "rna_view_for_mofa.csv"), index_col=0)
meth = pd.read_csv(os.path.join(M, "meth_view_for_mofa.csv"), index_col=0)
assert list(rna.index) == list(meth.index), "RNA and METH view matrices differ in sample order"
assert list(rna.columns) == list(meth.columns), "RNA and METH view matrices differ in feature order"

cells = rna.index.tolist()
genes = rna.columns.tolist()
n, g = len(cells), len(genes)
print(f"cells = {n}, genes = {g}", flush=True)

# Long-format table in the layout mofapy2 expects for set_data_df().
value = np.stack([rna.values, meth.values], axis=1).reshape(-1)
data = pd.DataFrame({
    "sample": np.repeat(cells, 2 * g),
    "group": ["g1"] * (n * 2 * g),
    "view": np.tile(np.repeat(["RNA", "METH"], g), n),
    "feature": np.tile(genes, 2 * n),
    "value": value,
})

from mofapy2.run.entry_point import entry_point  # noqa: E402  (after pandas setup for speed)

rows = []
for nf in [3, 5, 7, 9]:
    ent = entry_point()
    ent.set_data_options(scale_views=True)
    ent.set_data_df(data)
    ent.set_model_options(factors=nf, spikeslab_weights=True, ard_weights=True,
                          ard_factors=False)
    ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=42)
    ent.build()
    ent.run()

    r2 = ent.model.calculate_variance_explained()
    # mofapy2 returns proportions in a list indexed by group; views are sorted
    # alphabetically, so index 0 is METH and index 1 is RNA.
    arr = np.asarray(r2[0]) * 100.0
    views = ["METH", "RNA"]
    assert arr.shape[0] == 2, f"expected 2 views, got shape {arr.shape}"

    rec = {"n_factors": nf}
    for vi, v in enumerate(views):
        vals = arr[vi].ravel()
        rec[f"{v}_r2_total_pct"] = float(np.sum(vals))
        rec[f"{v}_r2_per_factor"] = ";".join(f"{x:.4f}" for x in vals)
    rows.append(rec)
    print(f"  {nf}f  RNA total = {rec['RNA_r2_total_pct']:.4f}%   "
          f"METH total = {rec['METH_r2_total_pct']:.4f}%", flush=True)

out = pd.DataFrame(rows)
out.to_csv(DEST, index=False)
print("\nwritten:", DEST)
print(out[["n_factors", "RNA_r2_total_pct", "METH_r2_total_pct"]].to_string(index=False))

_s = out.set_index("n_factors")["RNA_r2_total_pct"]
print(f"\nseven -> nine gain: {_s[9] - _s[7]:+.4f} pp")
print("deposited seven-factor model (mofa_multiomics_r2_per_view_v3.csv) RNA total = "
      "53.5432% for comparison")
