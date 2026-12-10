#!/usr/bin/env python
"""m25_v3_factor_dynamics.py
Characterize the CORRECTED (v3) MOFA+ model's 7 factors:
  A) Association with follicle stage (AF1-AF5) among 32 GV oocytes
     (Spearman rho vs ordinal stage + 1,000 stage-label permutations, seed=42)
  B) Projection of v3 RNA weights onto E0-E10 atlas cells (832 expected)
     per-stage pseudobulk + Spearman vs ordinal + 1,000 stage-label permutations
  C) Same as B with v3 METH weights (exploratory cross-view-space projection)

Outputs (all in data/processed/m4_mofa/):
  m25_v3_factor_dynamics_summary.csv
  m25_v3_atlas_projection_rna.csv
  m25_v3_atlas_projection_meth.csv
  m25_v3_stage_mean_rna.csv / m25_v3_stage_mean_meth.csv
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

import pandas as pd, numpy as np, os
from scipy.stats import spearmanr

BASE = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed")
OUT = f"{BASE}/m4_mofa"
RNG = np.random.default_rng(42)
NPERM = 1000

factors = pd.read_csv(f"{OUT}/mofa_multiomics_factors_v3.csv", index_col=0)
w_rna = pd.read_csv(f"{OUT}/mofa_multiomics_weights_RNA_v3.csv", index_col=0)
w_meth = pd.read_csv(f"{OUT}/mofa_multiomics_weights_METH_v3.csv", index_col=0)
fcols = [c for c in factors.columns if c.startswith("F")]
print("factors:", factors.shape, "| weights:", w_rna.shape, w_meth.shape)

# ---------- A) follicle-stage association (32 GV oocytes) ----------
# sample names like AF1_85 -> stage = prefix before '_'
def stage_of(sample):
    return sample.split("_")[0]
gv_stage = pd.Series([stage_of(s) for s in factors.index], index=factors.index)
stage_order = ["AF1","AF2","AF3","AF4","AF5"]
assert set(gv_stage.unique()) <= set(stage_order), gv_stage.unique()
ordinal = gv_stage.map({s: i for i, s in enumerate(stage_order)})

def perm_p(x, y, nperm=NPERM, seed_rng=RNG):
    obs, _ = spearmanr(x, y)
    y = np.asarray(y)
    cnt = 0
    for _ in range(nperm):
        r, _ = spearmanr(x, RNG.permutation(y))
        if abs(r) >= abs(obs):
            cnt += 1
    return obs, (cnt + 1) / (nperm + 1)

rows = []
for fc in fcols:
    rho, p = perm_p(factors[fc].values, ordinal.values)
    kw_grp = [factors.loc[gv_stage == s, fc].values for s in stage_order]
    from scipy.stats import kruskal
    H, pkw = kruskal(*kw_grp)
    rows.append(dict(factor=fc, view_dominant=("METH" if fc in ("F1","F3","F6") else "RNA"),
                     follicle_spearman_rho=round(rho, 4), follicle_perm_p=round(p, 4),
                     follicle_kruskal_H=round(H, 3), follicle_kruskal_p=round(pkw, 4)))
    print(f"  A {fc}: rho={rho:+.3f} perm_p={p:.3f} KW_p={pkw:.3f}", flush=True)
follicle_df = pd.DataFrame(rows)

# ---------- B/C) atlas projection ----------
expr = pd.read_csv(f"{BASE}/m7_expr_cellsxgenes.csv", index_col=0)
meta = pd.read_csv(f"{BASE}/m2_metadata.csv")
cell_stage = meta.set_index("cell")["stage"].to_dict()
valid = ["E0","E1","E2","E3","E4","E5","E6","E7","E8","E9","E10"]
common = sorted(set(w_rna.index) & set(expr.columns))
X = expr.loc[:, common]
st = pd.Series([cell_stage.get(c, "Unknown") for c in X.index], index=X.index)
mask = st.isin(valid)
X = X[mask]
st = st[mask]
print("atlas cells:", X.shape[0], "| common genes:", len(common))
Xs = (X.values - X.values.mean(0)) / np.clip(X.values.std(0), 1e-10, None)

def project_and_test(W_df, tag):
    W = W_df.loc[common, fcols].values
    Zp = pd.DataFrame(Xs @ W, index=X.index, columns=fcols)
    Zp["stage"] = st.values
    Zp.to_csv(f"{OUT}/m25_v3_atlas_projection_{tag}.csv")
    smean = Zp.groupby("stage")[fcols].mean()
    smean.to_csv(f"{OUT}/m25_v3_stage_mean_{tag}.csv")
    ordv = Zp["stage"].map({s: i for i, s in enumerate(valid)})
    out = []
    for fc in fcols:
        rho, p = perm_p(Zp[fc].values, ordv.values)
        out.append(dict(factor=fc, atlas_spearman_rho=round(rho, 4), atlas_perm_p=round(p, 4)))
        print(f"  {tag} {fc}: rho={rho:+.3f} perm_p={p:.3f}", flush=True)
    return pd.DataFrame(out)

rna_res = project_and_test(w_rna, "rna")
meth_res = project_and_test(w_meth, "meth")

summary = follicle_df.merge(rna_res, on="factor").merge(meth_res, on="factor")
summary.to_csv(f"{OUT}/m25_v3_factor_dynamics_summary.csv", index=False)
print(summary.to_string(index=False))
print("DONE m25_v3")
