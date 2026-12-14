#!/usr/bin/env python
"""Expression-matched gene-set permutation for the gene-span + keep-true-zero refit.

Permutation machinery copied verbatim from _build/evidence/sens_geneset_perm.py
(10,000 draws without replacement, seed 42, background = DESeq2-mappable genes with
pig GV expression, 10 expression bins, expanding-window matching).
"""
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control as bh_fdr

BASE = "E:/Workbuddy/2026-07-27-11-58-27"
HERE = os.path.dirname(os.path.abspath(__file__))
MF = os.path.join(BASE, "data/processed/m4_mofa")
DESEQ = os.path.join(BASE, "data/processed/deseq2/m15_deseq2_overall_IVFvsPA_stageAdj.csv")
N_PERM = 10000
rng = np.random.default_rng(42)

de = pd.read_csv(DESEQ)
de = de[de["gene_symbol"].notna()
        & ~de["gene_symbol"].astype(str).str.startswith("ENSSSCG")]
lfc_by_sym = {str(r["gene_symbol"]): float(r["log2FoldChange"]) for _, r in de.iterrows()}

pig = pd.read_csv(os.path.join(MF, "rna_view_for_mofa.csv"), index_col=0)
pig_mean = pig.mean(axis=0)
bg_genes = [g for g in lfc_by_sym if g in pig_mean.index]
bg_expr = pig_mean[bg_genes].values
bg_lfc = np.array([lfc_by_sym[g] for g in bg_genes])
edges = np.percentile(bg_expr, np.arange(0, 101, 10))
bmap = defaultdict(list)
for i, b in enumerate(np.clip(np.digitize(bg_expr, edges) - 1, 0, 9)):
    bmap[int(b)].append(i)
bmap = {b: np.array(v) for b, v in bmap.items()}
print(f"background n = {len(bg_genes)}", flush=True)


def top44(path, factor):
    w = pd.read_csv(path, index_col=0)
    return list(w[factor].abs().nlargest(44).index)


def gene_set_test(genes, obs_mean):
    genes_in = [g for g in genes if g in lfc_by_sym]
    obs_expr = np.array([pig_mean[g] if g in pig_mean.index else bg_expr.mean()
                         for g in genes_in])
    obs_b = np.clip(np.digitize(obs_expr, edges) - 1, 0, 9)
    n = len(genes_in)
    rho = np.zeros(N_PERM)
    used = np.zeros(len(bg_genes), dtype=bool)
    valid = 0
    for _ in range(N_PERM):
        used[:] = False
        picked = np.empty(n, dtype=np.int64)
        ok = True
        for k, fb in enumerate(obs_b):
            j = -1
            for span in range(10):
                lo, hi = max(0, fb - span), min(9, fb + span)
                cands = []
                for b in range(lo, hi + 1):
                    arr = bmap.get(b)
                    if arr is not None:
                        avail = arr[~used[arr]]
                        if len(avail):
                            cands.append(avail)
                if cands:
                    pool = np.concatenate(cands)
                    j = pool[rng.integers(len(pool))]
                    break
            if j < 0:
                ok = False
                break
            picked[k] = j
            used[j] = True
        if ok:
            rho[valid] = np.mean(bg_lfc[picked])
            valid += 1
    p = (1 + np.sum(np.abs(rho[:valid]) >= abs(obs_mean))) / (1 + valid)
    return p, len(genes_in), obs_mean


want = [("F1_span_keep0", f"{HERE}/out/weights_METH_keep0span.csv", "F1"),
        ("F6_span_keep0", f"{HERE}/out/weights_METH_keep0span.csv", "F6"),
        ("F2_span_keep0", f"{HERE}/out/weights_RNA_keep0span.csv", "F2"),
        ("F4_span_keep0", f"{HERE}/out/weights_RNA_keep0span.csv", "F4"),
        ("F1_published", f"{MF}/mofa_multiomics_weights_METH_v3.csv", "F1"),
        ("F4_published", f"{MF}/mofa_multiomics_weights_RNA_v3.csv", "F4"),
        ("F6_published", f"{MF}/mofa_multiomics_weights_METH_v3.csv", "F6")]

rows = []
for name, path, fac in want:
    genes = top44(path, fac)
    gi = [g for g in genes if g in lfc_by_sym]
    obs = float(np.mean([lfc_by_sym[g] for g in gi]))
    p, mapped, om = gene_set_test(genes, obs)
    rows.append({"gene_set": name, "mapped_n": mapped, "defined_n": 44,
                 "obs_mean_log2FC": round(om, 4), "empirical_p": p})
    print(f"{name:18s} mapped={mapped:3d} mean={om:+8.3f} P={p:.6f}", flush=True)

out = pd.DataFrame(rows)
out["bh_adj_p"] = bh_fdr(out["empirical_p"].values)
out["background_n"] = len(bg_genes)
out["n_perm"] = N_PERM
out["seed"] = 42
out.to_csv(f"{HERE}/out/perm_span_keep0.csv", index=False)
print(out.to_string(index=False), flush=True)
print("DONE", flush=True)
