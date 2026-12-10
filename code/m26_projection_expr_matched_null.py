#!/usr/bin/env python
"""m26_projection_expr_matched_null.py

Expression-matched gene-set null distribution for the atlas projection
trajectories reported in the manuscript (Fig. 3A-D).

Rationale
---------
For factor k the manuscript reports the Spearman correlation between the
per-stage pseudobulk projection score and developmental stage order (n = 11
stages, E0-E10). The projection is the full weighted sum over all 2,552 genes
that carry a MOFA+ weight, i.e. it is not restricted to the 44 leading genes.

The reported nominal P value answers only "is rho different from zero under
random stage ordering". It does not answer the question a reviewer will ask:
the atlas has a strong global developmental axis, so a weighted sum of almost
any expressed gene set can drift monotonically with stage. A gene-set null is
needed.

Design
------
The null keeps the estimator identical to the observed one and perturbs only
the gene identity of the leading genes:

    z_obs  = sum_g Xs[:, g] * w[g]                       (all 2,552 genes)
           = base_other + Xs[:, top44] @ w[top44]
    z_null = base_other + Xs[:, surrogate44] @ permute(w[top44])

`base_other` (the contribution of the 2,508 non-leading genes) is held fixed, so
the null differs from the observation ONLY in which genes carry the 44 weights.
This is the "is the signal specific to these genes, or would any comparably
expressed gene set do it" question.

Two surrogate pools, 10,000 permutations each, seed 42:

  (1) expression-matched: for each leading gene, a surrogate is drawn without
      replacement from the same atlas expression decile (10 rank bins of mean
      atlas expression across E0-E10), excluding the leading genes themselves.
      The 44 weights are then randomly permuted across the 44 surrogates, so the
      weight-magnitude distribution is preserved and the gene-weight pairing is
      destroyed.

  (2) unmatched: 44 genes drawn at random from all 2,508 non-leading genes,
      ignoring expression. This isolates how much of the trend is carried by
      expression level alone.

Empirical P = (1 + #{|rho_null| >= |rho_obs|}) / (1 + n_perm), two-sided.

Output
------
m4_mofa/m26_projection_expr_matched_null_v3.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Paths: by default this resolves to the archive layout
#   <root>/code/m26_projection_expr_matched_null.py
#   <root>/processed/m4_mofa/...            (weights, output)
#   <root>/processed/m26_atlas_expr_E0E10_weighted.csv  (829 E0-E10 cells x 2,552 weighted genes)
# Override with M26_BASE=/path/to/processed if your layout differs. The full atlas
# matrix m7_expr_cellsxgenes.csv also works if present; the trimmed submatrix is
# shipped instead because the full matrix is 238 MB and only these 2,552 genes and
# 829 cells are ever touched.
BASE = os.environ.get("M26_BASE") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "processed")
OUT = os.path.join(BASE, "m4_mofa")
_EXPR_TRIMMED = os.path.join(BASE, "m26_atlas_expr_E0E10_weighted.csv")
_EXPR_FULL = os.path.join(BASE, "m7_expr_cellsxgenes.csv")
EXPR = _EXPR_TRIMMED if os.path.exists(_EXPR_TRIMMED) else _EXPR_FULL
NPERM = int(os.environ.get("M26_NPERM", "10000"))
DRY = os.environ.get("M26_DRY") == "1"
SEED = 42
N_DECILE = 10
CHUNK = 500
NL = 44
STAGES = ["E0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "E10"]

# (view, factor) pairs reported in Fig. 3A-D and Results
TARGETS = [("rna", "F4"), ("meth", "F6"), ("meth", "F2"),
           ("meth", "F3"), ("rna", "F3"), ("rna", "F1")]


def rank_rho(M):
    """Spearman rho of every column of M (n_stage x n_col) against 1..n_stage.

    Assumes no ties, which holds for continuous projection scores; the observed
    value is cross-checked against scipy.stats.spearmanr inside main().
    """
    r = np.argsort(np.argsort(M, axis=0), axis=0).astype(np.float64) + 1.0
    r0 = np.arange(1.0, M.shape[0] + 1.0)[:, None]
    rc = r - r.mean(axis=0, keepdims=True)
    r0c = r0 - r0.mean()
    return (rc * r0c).sum(axis=0) / (np.sqrt((rc ** 2).sum(axis=0)) * np.sqrt((r0c ** 2).sum()))


def main():
    rng = np.random.default_rng(SEED)

    expr = pd.read_csv(EXPR, index_col=0)
    meta = pd.read_csv(os.path.join(BASE, "m2_metadata.csv"))
    w_rna = pd.read_csv(os.path.join(OUT, "mofa_multiomics_weights_RNA_v3.csv"), index_col=0)
    w_meth = pd.read_csv(os.path.join(OUT, "mofa_multiomics_weights_METH_v3.csv"), index_col=0)

    stage_of = meta.set_index("cell")["stage"].to_dict()
    common = sorted(set(w_rna.index) & set(w_meth.index) & set(expr.columns))
    X = expr.loc[:, common]
    st = pd.Series([stage_of.get(c, "Unknown") for c in X.index], index=X.index)
    keep = st.isin(STAGES)
    X, st = X[keep], st[keep]
    ordv = st.map({s: i for i, s in enumerate(STAGES)}).values
    print(f"genes carrying weights: {len(common)} | cells E0-E10: {X.shape[0]}", flush=True)

    V = X.values.astype(np.float64)
    Vs = (V - V.mean(0)) / np.clip(V.std(0), 1e-10, None)
    gene_mean = V.mean(0)

    edges = np.quantile(gene_mean, np.linspace(0, 1, N_DECILE + 1))
    decile = np.clip(np.searchsorted(edges[1:-1], gene_mean, side="right"), 0, N_DECILE - 1)
    print("expression-decile bin sizes:", [int((decile == d).sum()) for d in range(N_DECILE)], flush=True)

    st_idx = [np.where(ordv == i)[0] for i in range(len(STAGES))]

    def pseudobulk(z):
        return np.vstack([z[ix].mean(axis=0) for ix in st_idx])

    rows = []
    for view, tag in TARGETS:
        W_df = w_rna if view == "rna" else w_meth
        w = W_df.loc[common, tag].values
        top = np.argsort(-np.abs(w), kind="stable")[:NL]
        wtop = w[top]

        z_full = Vs @ w
        z_top = Vs[:, top] @ wtop
        base_other = z_full - z_top

        rho_obs, p_obs = spearmanr([z_full[ix].mean() for ix in st_idx], np.arange(len(STAGES)))
        assert abs(rank_rho(pseudobulk(z_full[:, None]))[0] - rho_obs) < 1e-9
        print(f"\n{view} {tag}: obs_rho={rho_obs:+.4f} nominal P={p_obs:.3g}", flush=True)

        # ---- surrogate index sets ----
        top_set = set(top.tolist())
        in_top = np.zeros(len(common), bool)
        in_top[top] = True
        usable_all = np.where(~in_top)[0]

        idx_m = np.empty((NPERM, NL), dtype=np.int32)
        for p in range(NPERM):
            pos = 0
            for d in range(N_DECILE):
                members = top[decile[top] == d]
                if len(members) == 0:
                    continue
                pool = np.where((decile == d) & (~in_top))[0]
                k = len(members)
                pick = rng.choice(pool, size=k, replace=(len(pool) < k))
                idx_m[p, pos:pos + k] = pick
                pos += k
            assert pos == NL, pos
        idx_u = np.array([rng.choice(usable_all, size=NL, replace=False) for _ in range(NPERM)],
                         dtype=np.int32)

        def null_rhos(idx):
            out = np.empty(NPERM)
            for s in range(0, NPERM, CHUNK):
                e = min(s + CHUNK, NPERM)
                blk = idx[s:e]
                n = len(blk)
                Wp = np.array([wtop[rng.permutation(NL)] for _ in range(n)])      # n x 44
                Xg = Vs[:, blk.T.ravel()].reshape(len(Vs), NL, n)                 # 829 x 44 x n
                z = base_other[:, None] + np.einsum("cgp,gp->cp", Xg, Wp.T)
                out[s:e] = rank_rho(pseudobulk(z))
            return out

        rho_m = null_rhos(idx_m)
        rho_u = null_rhos(idx_u)

        def emp(null):
            return (1.0 + float(np.sum(np.abs(null) >= abs(rho_obs) - 1e-12))) / (NPERM + 1.0)

        rows.append(dict(
            projection=view, factor=tag, n_leading=NL, n_genes_total=len(common),
            obs_rho=round(float(rho_obs), 4), obs_nominal_p=float(f"{p_obs:.3g}"),
            matched_null_median=round(float(np.median(rho_m)), 4),
            matched_null_abs_q95=round(float(np.quantile(np.abs(rho_m), 0.95)), 4),
            matched_null_max_abs=round(float(np.abs(rho_m).max()), 4),
            matched_empirical_p=round(emp(rho_m), 4),
            unmatched_null_median=round(float(np.median(rho_u)), 4),
            unmatched_null_abs_q95=round(float(np.quantile(np.abs(rho_u), 0.95)), 4),
            unmatched_empirical_p=round(emp(rho_u), 4),
            n_perm=NPERM, seed=SEED))
        print(f"   matched  : median={np.median(rho_m):+.3f} |q|95={np.quantile(np.abs(rho_m), .95):.3f} "
              f"max|.|={np.abs(rho_m).max():.3f} P={emp(rho_m):.4f}", flush=True)
        print(f"   unmatched: median={np.median(rho_u):+.3f} |q|95={np.quantile(np.abs(rho_u), .95):.3f} "
              f"P={emp(rho_u):.4f}", flush=True)

    df = pd.DataFrame(rows)
    out_csv = os.path.join(OUT, "m26_projection_expr_matched_null_v3.csv")
    if DRY:
        print(f"\n[DRY] would write {out_csv}")
    else:
        df.to_csv(out_csv, index=False)
        print(f"\nWROTE {out_csv}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
