#!/usr/bin/env python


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
# ============================================================================
# ⚠️  本脚本的 F1 权重取值方式不可靠，输出已于 2026-12-10 修正。
#
# 第 73 行附近写的是 `W_rna = W_list[1]  # RNA view is index 1`，
# 但 mofapy2 的 W_list **view 顺序在两次运行之间会翻转**：
#   - v2 那次运行 W_list[1] 实际拿到 METH，得到 core5 = 5/5（正确，Table S5 来源）
#   - v3 那次运行 W_list[1] 拿到 RNA，得到 core5 = 0/5（指标误用）
# F1 方差 57.83% 在 methylation view、仅 0.0022% 在 RNA view，
# 其 RNA 权重为 2e-4 量级噪声，在该 view 上做「F1 稳定性」必然得到假阴性。
#
# 请改用 **code/m24b_p1_stability_dualview_v3.py**：
#   它用匈牙利匹配把模型列对齐到存档 v3 权重来确定「F1 是哪一列」，
#   并并列报告 METH / RNA 两个 view，不需要重新训练。
#   输出见 processed/m4_mofa/STABILITY_TABLES_README.md
#
# 本文件保留仅为追溯 v2 → v3 的修订历史，请勿用于生成新的结果。
# ============================================================================
"""P1 stability (v3) — A: LO-donor MOFA+; B: factor-number sensitivity.

v3 修正：train_mofa 的 value 列改为 np.stack 交错组装（与 m13b_mofa_v3_fixed.py 一致），
修复 v2 的 block-wise 错位 Bug1；W_rna 仍取 hdf5 view order index 1 (RNA)。
仅跑 A/B 两部分（C perturbation 阴性对照已在任务2置换检验覆盖）。

Two analyses (v3 task scope: A and B only):
  A) LO-donor MOFA+ stability: retrain MOFA+ 5 times, each excluding one donor.
     Check if F1 core genes (DNMT1, ZP3, ZP4, GDF9, RARRES1) remain in
     top-10 across all 5 leave-one-donor-out runs.
  B) Factor number sensitivity: run MOFA+ with 3, 5, 7, 9 factors.
     Check consistency of F1-F4 gene assignments.

Inputs:
  data/processed/m4_mofa/rna_view_for_mofa.csv  (32 cells)
  data/processed/m4_mofa/meth_view_for_mofa.csv
  data/processed/m2_metadata.csv
  data/processed/pyscenic_out/regulons_coexpr.csv

Outputs:
  data/processed/m4_mofa/p1_lo_donor_stability_v3.csv
  data/processed/m4_mofa/p1_factor_sensitivity_v3.csv
  data/processed/m4_mofa/p1_null_perturbation_v3.csv
  data/processed/m4_mofa/figure_p1_stability_v3.png
"""
import os, sys, json
import pandas as pd, numpy as np
from collections import defaultdict
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed")
MFA  = f"{BASE}/m4_mofa"
OUT  = MFA

rna = pd.read_csv(f"{MFA}/rna_view_for_mofa.csv", index_col=0)
meth = pd.read_csv(f"{MFA}/meth_view_for_mofa.csv", index_col=0)
meta = pd.read_csv(f"{BASE}/m2_metadata.csv")
donor_map = meta.set_index("cell")["donor"].to_dict()

cells = rna.index.tolist()
genes = rna.columns.tolist()
donors = [donor_map[c] for c in cells]
n, g = len(cells), len(genes)
core_f1 = {"DNMT1", "ZP3", "ZP4", "GDF9", "RARRES1"}

print(f"Cells: {n}, Genes: {g}, Donors: {set(donors)}", flush=True)
print(f"Core F1 genes: {core_f1}", flush=True)

from mofapy2.run.entry_point import entry_point

def train_mofa(rna_data, meth_data, factors=7, seed=42):
    """Train a MOFA+ model and return F1 positive-weight genes."""
    data = pd.DataFrame({
        "sample": np.repeat(rna_data.index, 2*g),
        "group": ["g1"] * (len(rna_data) * 2 * g),
        "view":  np.tile(np.repeat(["RNA", "METH"], g), len(rna_data)),
        "feature": np.tile(genes, 2 * len(rna_data)),
        "value":  np.stack([rna_data.values, meth_data.values], axis=1).reshape(-1),
    })
    ent = entry_point()
    ent.set_data_options(scale_views=True)
    ent.set_data_df(data)
    ent.set_model_options(factors=factors, spikeslab_weights=True, ard_weights=True, ard_factors=False)
    ent.set_train_options(iter=1000, convergence_mode="medium", verbose=False, seed=seed)
    ent.build()
    ent.run()
    Z = ent.model.nodes["Z"].getExpectations()["E"]
    W_list = [w["E"] for w in ent.model.nodes["W"].getExpectations()]
    W_rna = W_list[1]  # RNA view is index 1 (view 0 = METH, view 1 = RNA)
    f1_pos = pd.Series(W_rna[:, 0], index=genes).sort_values(ascending=False)
    return {
        "f1_top10": set(f1_pos.head(10).index),
        "f1_top10_vals": dict(f1_pos.head(10)),
        "f1_core_in_top10": [g in f1_pos.head(10).index for g in core_f1],
        "n_cells": len(rna_data),
        "n_factors": factors,
    }

# ====== A: LO-donor MOFA+ stability ======
print("\n=== A: Leave-One-Donor-Out MOFA+ stability ===")
all_donors = sorted(set(donors))
lo_results = []
full_result = train_mofa(rna, meth, factors=7, seed=42)  # full model
print(f"Full model: F1 top10 = {sorted(full_result['f1_top10'])}", flush=True)
print(f"Core F1 in full top10: {sum(full_result['f1_core_in_top10'])}/{len(core_f1)}", flush=True)

for exclude in all_donors:
    mask = [d != exclude for d in donors]
    rna_sub = rna.iloc[mask]
    meth_sub = meth.iloc[mask]
    res = train_mofa(rna_sub, meth_sub, factors=7, seed=42)
    lo_results.append({
        "excluded_donor": exclude,
        "n_cells": res["n_cells"],
        "f1_top10": ";".join(sorted(res["f1_top10"])),
        "core_f1_present": sum(res["f1_core_in_top10"]),
        "core_f1_total": len(core_f1),
    })
    print(f"  -{exclude}: n={res['n_cells']}, core F1 in top10={sum(res['f1_core_in_top10'])}/{len(core_f1)}", flush=True)

lo_df = pd.DataFrame(lo_results)
lo_df.to_csv(f"{OUT}/p1_lo_donor_stability_v3.csv", index=False)
print(f"LO-donor stability: mean core F1 present = {lo_df['core_f1_present'].mean():.1f}/{len(core_f1)}", flush=True)

# ====== B: Factor number sensitivity ======
print("\n=== B: Factor number sensitivity (3/5/7/9) ===")
factor_results = []
for nf in [3, 5, 7, 9]:
    res = train_mofa(rna, meth, factors=nf, seed=42)
    factor_results.append({
        "n_factors": nf,
        "f1_top10": ";".join(sorted(res["f1_top10"])),
        "core_f1_present": sum(res["f1_core_in_top10"]),
        "core_f1_total": len(core_f1),
    })
    print(f"  {nf} factors: F1 top10 core present = {sum(res['f1_core_in_top10'])}/{len(core_f1)}", flush=True)

fac_df = pd.DataFrame(factor_results)
fac_df.to_csv(f"{OUT}/p1_factor_sensitivity_v3.csv", index=False)


# ====== SUMMARY (A/B only, v3) ======
print("\n=== P1 v3 SUMMARY (A/B) ===")
print(f"A: LO-donor — mean core F1 genes in top-10 = {lo_df['core_f1_present'].mean():.2f}/{len(core_f1)} "
      f"across {len(all_donors)} donors")
print(f"B: Factor sensitivity — core F1 present at 3/5/7/9 factors = "
      f"{list(fac_df['core_f1_present'])}")
print("DONE m24_p1_stability_v3 (A/B only)")
