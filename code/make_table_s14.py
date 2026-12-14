#!/usr/bin/env python
"""Build Supplementary Table S14: sensitivity of the MOFA+ decomposition to input preprocessing.

Revision 2026-12-12 (pass L). The "true zeros kept" column of Table S14 is now defined on the
GENE-SPAN interval (start-1..end-1 = the published interval definition) with genuinely
unmethylated genes retained. The previous revision reported the gene-BODY proxy refit in that
column, which changed the interval AND the zero rule simultaneously, so the difference could not
be attributed to zero handling alone (see _cgmap_span_returned/v4/out/REPORT_span_keep0.md, §3).
Gene-body numbers are retained in this CSV under *_body_audit columns for audit only; they are
NOT the values printed in Table S14.

Output : data/processed/m4_mofa/Table_S14_sensitivity_v3.csv
Consumer: Supplementary Table S14 (04_Supplementary_Figures_and_Tables.docx, table index 18)
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
MF = f"{BASE}/m4_mofa"
OUT = f"{MF}/Table_S14_sensitivity_v3.csv"

SPAN_DIR = f"{MF}/cgmap_span_keep0"
SPAN_R2 = f"{SPAN_DIR}/r2_per_view_keep0span.csv"
SPAN_FACTORS = f"{SPAN_DIR}/factors_keep0span.csv"
BODY_CMP = f"{MF}/sensitivity_meth_fixed/comparison_meth_fixed.csv"
CPM_CMP = f"{MF}/sensitivity_cpm/comparison_cpm_vs_orig.csv"
PUB_FACTORS = f"{MF}/mofa_multiomics_factors_v3.csv"
PERM = f"{MF}/geneset_test/gene_set_permutation_sensitivity.csv"

cpm = pd.read_csv(CPM_CMP)
perm = pd.read_csv(PERM)
body = pd.read_csv(BODY_CMP) if os.path.exists(BODY_CMP) else None

# gene-span + keep-true-zero refit: per-view variance shares
span = pd.read_csv(SPAN_R2)                       # columns: factor, view, r2_pct
span_r2 = {(r.factor, r.view): float(r.r2_pct) for r in span.itertuples()}

# gene-span + keep-true-zero refit: factor-score concordance, recomputed from stored scores
pf = pd.read_csv(PUB_FACTORS, index_col=0)
sf = pd.read_csv(SPAN_FACTORS, index_col=0)
assert list(pf.index) == list(sf.index), "cell order differs between published and span factor tables"
cells = list(pf.index)


def score_r(fac):
    return float(np.corrcoef(pf.loc[cells, fac].to_numpy(float),
                             sf.loc[cells, fac].to_numpy(float))[0, 1])


# library-size correlation per factor (recomputed from raw counts, as before)
rc = pd.read_csv(f"{BASE}/m7_raw_counts.csv.gz", index_col=0)
rna = pd.read_csv(f"{MF}/rna_view_for_mofa.csv", index_col=0)
lib = rc[list(rna.index)].sum(axis=0).values
rho = {c: float(spearmanr(pf.loc[list(rna.index), c].values, lib).statistic) for c in pf.columns}

rows = []
for fac in pf.columns:
    a = cpm[cpm.factor == fac].iloc[0]
    row = {
        "factor": fac,
        "r2_RNA_published": round(float(a.r2_RNA_orig), 2),
        "r2_RNA_lnCPM": round(float(a.r2_RNA_cpm), 2),
        "r2_METH_published": round(float(a.r2_METH_orig), 2),
        "r2_METH_lnCPM": round(float(a.r2_METH_cpm), 2),
        # --- the two columns that feed Table S14's "true zeros kept" value ---
        "r2_METH_truezeros": round(span_r2[(fac, "METH")], 2),
        "r2_RNA_truezeros": round(span_r2[(fac, "RNA")], 2),
        "score_r_lnCPM": round(float(a.score_r), 3),
        "score_r_truezeros": round(score_r(fac), 3),
        "spearman_vs_library_size": round(rho[fac], 3),
        "truezeros_interval": "gene span (start-1..end-1); true zeros kept",
        "truezeros_source": "cgmap_span_keep0/r2_per_view_keep0span.csv",
    }
    if body is not None:
        b = body[body.factor == fac].iloc[0]
        row["r2_METH_truezeros_body_audit"] = round(float(b.r2_METH_fixed), 2)
        row["r2_RNA_truezeros_body_audit"] = round(float(b.r2_RNA_fixed), 2)
        row["score_r_truezeros_body_audit"] = round(float(b.score_r), 3)
    rows.append(row)

t = pd.DataFrame(rows)
t.to_csv(OUT, index=False)
print(t.to_string(index=False))

print("\npermutation on alternative gene sets:")
print(perm.to_string(index=False))

print("\nheadline contrasts (as printed in Table S14)")
print("  F1 METH variance 57.83 -> %.2f (true zeros, gene span)" % t.loc[t.factor == "F1", "r2_METH_truezeros"].iloc[0])
print("  F3 METH variance 14.68 -> %.2f (true zeros, gene span)" % t.loc[t.factor == "F3", "r2_METH_truezeros"].iloc[0])
print("  F4 RNA  variance 11.14 -> %.2f (lnCPM), -> %.2f (true zeros)"
      % (t.loc[t.factor == "F4", "r2_RNA_lnCPM"].iloc[0], t.loc[t.factor == "F4", "r2_RNA_truezeros"].iloc[0]))
print("  F1 rho with library size %.2f, F4 %.2f, F2 %.2f"
      % (t.loc[t.factor == "F1", "spearman_vs_library_size"].iloc[0],
         t.loc[t.factor == "F4", "spearman_vs_library_size"].iloc[0],
         t.loc[t.factor == "F2", "spearman_vs_library_size"].iloc[0]))
print("saved", OUT)
