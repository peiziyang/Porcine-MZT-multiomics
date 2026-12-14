#!/usr/bin/env python
"""Per-factor RNA vs methylation weight correlation for the deposited seven-factor model.

Why this script exists
----------------------
The manuscript quotes a maximum cross-view weight correlation of |r| = 0.132 (F2)
in the abstract, the Results, the Fig. 1 legend, and Supplementary Table S4.
Until v3.4 no script and no standalone table in the archive produced that number:
the only cross-view table shipped was `factor_cross_view_v2.csv`, which belongs to
the superseded v2 factor model (F1 = 0.837, F2 = 0.022, F5 = 0.131). Anyone
checking the manuscript against the archive would therefore fail to reproduce it,
and could misread the maximum as F5 rather than F2.

This script recomputes the correlations from the deposited v3 weight matrices and
writes `factor_cross_view_v3.csv`. Output is identical, to the last printed digit,
to the values already tabulated in Supplementary Table S4, so the table can now be
regenerated from the archive rather than transcribed by hand.

Definition
----------
For each factor k, r is the Pearson correlation between the two length-G weight
vectors w_RNA[:, k] and w_METH[:, k], taken over the genes shared by both views in
their stored order (the two matrices are row-aligned; this is asserted). The
p value is the two-sided test of H0: r = 0 with n = G observations. Only the
present model is reported.

Inputs
------
processed/m4_mofa/mofa_multiomics_weights_RNA_v3.csv
processed/m4_mofa/mofa_multiomics_weights_METH_v3.csv
processed/m4_mofa/mofa_multiomics_r2_per_view_v3.csv   (F1-F7 label order only)

Output
------
processed/m4_mofa/factor_cross_view_v3.csv
"""
import os

import pandas as pd
from scipy.stats import pearsonr

_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
M = os.path.join(ROOT, "processed", "m4_mofa")

rna = pd.read_csv(os.path.join(M, "mofa_multiomics_weights_RNA_v3.csv"), index_col=0)
met = pd.read_csv(os.path.join(M, "mofa_multiomics_weights_METH_v3.csv"), index_col=0)

# The two views must be row-aligned on the same gene order, and share the same
# factor columns; a silent misalignment here would produce a meaningless r.
assert list(rna.index) == list(met.index), "RNA and METH weight matrices are not row-aligned"
assert list(rna.columns) == list(met.columns), "RNA and METH weight matrices differ in factor labels"
G = len(rna)
FAC = list(rna.columns)

rows = []
for f in FAC:
    a = rna[f].to_numpy(dtype=float)
    b = met[f].to_numpy(dtype=float)
    r, p = pearsonr(a, b)
    rows.append({
        "factor": f,
        "n_genes": G,
        "rna_meth_weight_r": round(float(r), 6),
        "p": float(p),
        "abs_r": round(abs(float(r)), 6),
    })

out = pd.DataFrame(rows)
dest = os.path.join(M, "factor_cross_view_v3.csv")
out.to_csv(dest, index=False)

print(out.to_string(index=False))
imax = int(out["abs_r"].idxmax())
print(f"\nmax |r| = {out.loc[imax, 'abs_r']:.6f} at {out.loc[imax, 'factor']} "
      f"(p = {out.loc[imax, 'p']:.3e}, n = {G} genes)")
print("written:", dest)
