#!/usr/bin/env python
"""m25b_v3_factor_dynamics_pseudobulk.py
Manuscript-caliber temporal analysis for the CORRECTED (v3) MOFA+ model:
  - Per-stage pseudobulk means (n=11 stages E0-E10) -> Spearman vs ordinal
    (manuscript caliber, avoids cell-level pseudo-replication)
  - Stage-label permutation: 10,000 iterations (seed=42) at pseudobulk level
  - Per-cell Spearman reported as sensitivity
  - Projection score scale check (SD) to flag near-zero-signal projections
  - Follicle-stage association with 10,000 permutations
Outputs:
  m25b_v3_temporal_summary.csv
  m25b_v3_projection_scale_check.csv
"""

# --- archive portability ---------------------------------------------------
# The scripts were written against the author's local working tree. Every
# hard-coded root passes through _arch_base(), which returns the original path
# whenever it exists (so behaviour on the author's machine is unchanged) and
# otherwise maps it onto the extracted archive.
def _arch_base(p):
    import os as _o
    p = str(p)
    if _o.path.exists(p):
        return p
    _archive = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))
    _marker = "2026-07-27-11-58-27"
    if _marker in p:
        rel = p.split(_marker, 1)[1].lstrip("/\\").replace("\\", "/")
        # the archive stores processed/ at the repository root, not under data/
        if rel == "data" or rel.startswith("data/"):
            rel = rel[4:].lstrip("/")
        return _o.path.join(_archive, rel) if rel else _archive
    return p
# ---------------------------------------------------------------------------

import pandas as pd, numpy as np
from scipy.stats import spearmanr, kruskal

BASE = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed")
OUT = f"{BASE}/m4_mofa"
RNG = np.random.default_rng(42)
NPERM = 10000
valid = ["E0","E1","E2","E3","E4","E5","E6","E7","E8","E9","E10"]

factors = pd.read_csv(f"{OUT}/mofa_multiomics_factors_v3.csv", index_col=0)
w_rna = pd.read_csv(f"{OUT}/mofa_multiomics_weights_RNA_v3.csv", index_col=0)
w_meth = pd.read_csv(f"{OUT}/mofa_multiomics_weights_METH_v3.csv", index_col=0)
fcols = [c for c in factors.columns if c.startswith("F")]

def perm_p(x, y, nperm=NPERM):
    obs, _ = spearmanr(x, y)
    y = np.asarray(y); cnt = 0
    for _ in range(nperm):
        r, _ = spearmanr(x, RNG.permutation(y))
        if abs(r) >= abs(obs): cnt += 1
    return obs, (cnt + 1) / (nperm + 1)

# ---- follicle stage (10k perms) ----
gv_stage = pd.Series([s.split("_")[0] for s in factors.index], index=factors.index)
ordinal_gv = gv_stage.map({s: i for i, s in enumerate(["AF1","AF2","AF3","AF4","AF5"])}).values
fol_rows = []
for fc in fcols:
    rho, p = perm_p(factors[fc].values, ordinal_gv)
    fol_rows.append(dict(factor=fc, follicle_spearman_rho=round(rho,4), follicle_perm_p_10k=round(p,4)))
    print(f"  GV {fc}: rho={rho:+.3f} perm_p={p:.4f}", flush=True)

# ---- atlas projections ----
expr = pd.read_csv(f"{BASE}/m7_expr_cellsxgenes.csv", index_col=0)
meta = pd.read_csv(f"{BASE}/m2_metadata.csv")
cell_stage = meta.set_index("cell")["stage"].to_dict()
common = sorted(set(w_rna.index) & set(expr.columns))
X = expr.loc[:, common]
st = pd.Series([cell_stage.get(c, "Unknown") for c in X.index], index=X.index)
mask = st.isin(valid); X = X[mask]; st = st[mask]
Xs = (X.values - X.values.mean(0)) / np.clip(X.values.std(0), 1e-10, None)
ordv = st.map({s: i for i, s in enumerate(valid)}).values

scale_rows, res_rows = [], []
for tag, W_df in [("rna", w_rna), ("meth", w_meth)]:
    W = W_df.loc[common, fcols].values
    Zp = pd.DataFrame(Xs @ W, index=X.index, columns=fcols)
    Zp["stage"] = st.values
    for fc in fcols:
        sd = float(Zp[fc].std())
        # per-stage pseudobulk
        pmean = Zp.groupby("stage")[fc].mean().reindex(valid).values
        rho_pb, p_pb = perm_p(pmean, np.arange(len(valid)))
        # per-cell sensitivity
        rho_cell, _ = spearmanr(Zp[fc].values, ordv)
        scale_rows.append(dict(projection=tag, factor=fc, proj_score_sd=round(sd,4),
                               scale_flag="LOW" if sd < 0.05 else "ok"))
        res_rows.append(dict(projection=tag, factor=fc,
                             pseudobulk_rho=round(rho_pb,4), pseudobulk_perm_p_10k=round(p_pb,4),
                             percell_rho=round(rho_cell,4)))
        print(f"  {tag} {fc}: SD={sd:.3f} | pseudobulk rho={rho_pb:+.3f} perm_p={p_pb:.4f} | percell rho={rho_cell:+.3f}", flush=True)

pd.DataFrame(res_rows).to_csv(f"{OUT}/m25b_v3_temporal_summary.csv", index=False)
pd.DataFrame(scale_rows).to_csv(f"{OUT}/m25b_v3_projection_scale_check.csv", index=False)
pd.DataFrame(fol_rows).to_csv(f"{OUT}/m25b_v3_follicle_summary_10k.csv", index=False)
print("DONE m25b_v3")
