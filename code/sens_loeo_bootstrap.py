#!/usr/bin/env python
"""Pass K: leave-one-embryo-out and bootstrap B=2000 for the embryo-level pseudobulk model.

Answers the remaining items of the second external review:
  P1-4  IVF|1-cell-3 contributes only ~0.20 M counts (others 22-101 M). Remove it
        and refit; does the F4 effect survive?
  P1-2  the published CI used B = 200 resamples; raise it to 2,000 and state the
        resampling unit (embryos, stratified by condition x stage).

Logic (size factors, moment dispersion, NB2 IRLS, design ~ stage + condition,
expression-matched permutation) is copied from
scripts/m16d_nbglm_embryo_sensitivity_v3.py so that the only difference from the
published analysis is the embryo set / resample number.

Input  m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/pseudobulk_counts_per_embryo_nbglm_v3.csv
Output m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/loeo_*  and  bootstrap2000_*
"""
import os
import numpy as np
import pandas as pd
from scipy.special import gammaln
from collections import defaultdict

BASE = "E:/Workbuddy/2026-07-27-11-58-27"
RES = f"{BASE}/data/processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3"
MF = f"{BASE}/data/processed/m4_mofa"
LN2 = np.log(2)
rng = np.random.default_rng(42)

pseudo = pd.read_csv(f"{RES}/pseudobulk_counts_per_embryo_nbglm_v3.csv", index_col=0)
print("pseudobulk:", pseudo.shape, flush=True)


def parse_embryo(col):
    cond, rest = col.split("|")
    stage = rest.split("-")[0]
    return cond, f"c{stage}"


meta_emb = pd.DataFrame(
    [dict(embryo=c, condition=parse_embryo(c)[0], stage=parse_embryo(c)[1]) for c in pseudo.columns]
).set_index("embryo")
print(meta_emb.groupby(["condition", "stage"]).size().to_string(), flush=True)

res_emb_pub = pd.read_csv(f"{RES}/nbglm_embryo_level_PAvsIVF_stageAdj_v3.csv")
s4 = pd.read_csv(f"{MF}/geneset_test/Table_S4_gene_set_membership_v3.csv")
FACTORS = ["F1", "F2", "F4", "F6"]


def size_factors(counts_mat):
    vals = counts_mat.values.astype(float)
    with np.errstate(divide="ignore"):
        logv = np.log(vals)
    allpos = np.isfinite(logv).all(axis=1)
    if allpos.sum() < 2:
        return np.ones(vals.shape[1])
    geomean = np.exp(logv[allpos].mean(axis=1))
    sf = np.median(vals[allpos] / geomean[:, None], axis=0)
    sf = sf / sf.mean()
    return np.where(np.isfinite(sf) & (sf > 0), sf, 1.0)


def nb_fit(Y, X, sf, max_iter=200, tol=1e-8):
    G, N = Y.shape
    p = X.shape[1]
    off = np.log(sf)
    norm = Y / sf[None, :]
    m = norm.mean(axis=1)
    v = norm.var(axis=1, ddof=1)
    alpha = np.where(m > 0, (v - m) / np.maximum(m ** 2, 1e-9), 1.0)
    alpha = np.clip(alpha, 0.01, 10.0)
    beta = np.zeros((G, p))
    Xa = np.asarray(X, float)
    RIDGE = 1e-8
    for i in range(G):
        y = Y[i].astype(float)
        a = alpha[i]
        ivf = Xa[:, -1] == 0
        pa = Xa[:, -1] == 1
        b = np.zeros(p)
        b[0] = np.log(y.mean() + 0.5)
        b[-1] = np.clip(np.log((y[pa].mean() + 0.5) / (y[ivf].mean() + 0.5)), -30, 30)

        def loglik(bb):
            mu = np.exp(np.clip(Xa @ bb + off, -20, 20))
            r = 1.0 / a
            return np.sum(gammaln(y + r) - gammaln(r) - gammaln(y + 1)
                          + r * np.log(r) + y * np.log(mu) - (y + r) * np.log(r + mu))

        f_cur = loglik(b)
        for _ in range(max_iter):
            eta = np.clip(Xa @ b + off, -20, 20)
            mu = np.exp(eta)
            W = np.maximum(mu / (1 + a * mu), 1e-10)
            z = (eta - off) + (y - mu) / mu
            A = Xa.T @ (Xa * W[:, None]) + RIDGE * np.eye(p)
            try:
                step = np.linalg.solve(A, Xa.T @ (W * z))
            except np.linalg.LinAlgError:
                break
            improved = False
            frac = 1.0
            for _h in range(25):
                b_new = np.clip(b + frac * (step - b), -30, 30)
                f_new = loglik(b_new)
                if f_new >= f_cur - 1e-9:
                    improved = True
                    break
                frac *= 0.5
            if not improved:
                break
            delta = np.max(np.abs(b_new - b))
            b, f_cur = b_new, f_new
            if delta < tol:
                break
        beta[i] = b
    return beta


def design(meta):
    return np.column_stack([
        np.ones(len(meta)),
        (meta["stage"] == "c2").astype(float),
        (meta["stage"] == "c4").astype(float),
        (meta["stage"] == "c8").astype(float),
        (meta["condition"] == "PA").astype(float),
    ])


def refit(pseudo_mat, meta, label, gene_filter=True):
    keep = ((pseudo_mat >= 10).sum(axis=1) >= 3) if gene_filter else pd.Series(True, index=pseudo_mat.index)
    cm = pseudo_mat[keep]
    sf = size_factors(cm)
    beta = nb_fit(cm.values.astype(float), design(meta), sf)
    out = pd.DataFrame({
        "gene": cm.index,
        "gene_symbol": [g for g in cm.index],
        "log2FoldChange": beta[:, -1] / LN2,
    })
    # map Ensembl -> symbol through the published table where possible
    mp = dict(zip(res_emb_pub["gene"], res_emb_pub["gene_symbol"]))
    out["gene_symbol"] = out["gene"].map(mp).fillna(out["gene"])
    print(f"[{label}] genes kept {cm.shape[0]}, sf range {sf.min():.3g}-{sf.max():.3g}", flush=True)
    return out


def set_means(res, factors=FACTORS):
    rows = []
    for fac in factors:
        genes = s4.loc[s4["factor"] == fac, "gene"].tolist()
        sub = res[res["gene_symbol"].isin(genes)]
        lfc = sub["log2FoldChange"].values
        rows.append(dict(gene_set=fac, mapped_n=len(lfc),
                         mean_log2FC=float(np.mean(lfc)) if len(lfc) else np.nan,
                         median_log2FC=float(np.median(lfc)) if len(lfc) else np.nan))
    return pd.DataFrame(rows)


# ---------- 1) leave-one-embryo-out ----------
print("\n== LOEO: drop IVF|1-cell-3 ==", flush=True)
full = refit(pseudo, meta_emb, "full")
loeo = pseudo.drop(columns=["IVF|1-cell-3"])
meta_loeo = meta_emb.drop(index=["IVF|1-cell-3"])
red = refit(loeo, meta_loeo, "LOEO")

a = set_means(full).rename(columns={"mean_log2FC": "mean_full", "median_log2FC": "median_full"})
b = set_means(red).rename(columns={"mean_log2FC": "mean_LOEO", "median_log2FC": "median_LOEO"})
cmp = a.merge(b, on=["gene_set", "mapped_n"])
cmp["delta_mean"] = cmp["mean_LOEO"] - cmp["mean_full"]
cmp.to_csv(f"{RES}/loeo_comparison_v3.csv", index=False)
print(cmp.to_string(), flush=True)

# per-gene concordance of the condition effect
m = full.set_index("gene_symbol")["log2FoldChange"].align(red.set_index("gene_symbol")["log2FoldChange"], join="inner")
print("per-gene LFC correlation full vs LOEO: r = %.4f over %d genes" % (m[0].corr(m[1]), len(m)), flush=True)

# ---------- 2) bootstrap B=2000 ----------
print("\n== bootstrap B=2000 (unit = embryo, stratified by condition x stage) ==", flush=True)
emb_cols = list(loeo.columns)
gene_keep = ((pseudo >= 10).sum(axis=1) >= 3)
counts_f = pseudo[gene_keep]
B = 2000
boot = {f: np.zeros(B) for f in FACTORS}
for b_i in range(B):
    cols = []
    for s in ["c1", "c2", "c4", "c8"]:
        for cond in ["IVF", "PA"]:
            pool = [c for c in counts_f.columns
                    if meta_emb.loc[c, "condition"] == cond and meta_emb.loc[c, "stage"] == s
                    and c != "IVF|1-cell-3"]
            if pool:
                cols += list(rng.choice(pool, len(pool), replace=True))
    X = design(meta_emb.loc[cols])
    for fac in FACTORS:
        genes = s4.loc[s4["factor"] == fac, "gene"].tolist()
        f_genes = res_emb_pub.loc[res_emb_pub["gene_symbol"].isin(genes), "gene"].tolist()
        sub = counts_f.loc[[g for g in f_genes if g in counts_f.index], cols]
        sf = size_factors(sub)
        beta = nb_fit(sub.values.astype(float), X, sf)
        boot[fac][b_i] = float(np.mean(beta[:, -1] / LN2))
    if (b_i + 1) % 250 == 0:
        print(f"  {b_i+1}/{B}", flush=True)

ci = []
for fac in FACTORS:
    v = boot[fac]
    ci.append(dict(gene_set=fac, B=B, boot_mean=float(v.mean()),
                   ci95_low=float(np.percentile(v, 2.5)), ci95_high=float(np.percentile(v, 97.5)),
                   sd=float(v.std(ddof=1))))
ci = pd.DataFrame(ci)
ci.to_csv(f"{RES}/bootstrap2000_ci_summary_v3.csv", index=False)
pd.DataFrame(boot).to_csv(f"{RES}/bootstrap2000_draws_v3.csv", index=False)
print(ci.to_string(), flush=True)

pub = pd.read_csv(f"{RES}/bootstrap_ci_summary_nbglm_v3.csv")
print("\npublished (B=200):", flush=True)
print(pub.to_string(), flush=True)
print("DONE", flush=True)
