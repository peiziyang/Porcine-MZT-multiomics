# NOTE: 本文件由 _p1_core5_aligned.py 生成，绝对路径已改写为相对仓库根，
#       可在仓库内直接运行： python code/m24b_p1_stability_dualview_v3.py
#       依赖：numpy / pandas / scipy / mofapy2（训练非必需，本脚本只读已存盘权重）
#!/usr/bin/env python
"""生成可替换上传包的修正版 p1 稳定性表：严格按「对齐后的 F1」取值，双 view 并列。

为什么要这个脚本
----------------
上传包（Zenodo v3.1 与 GitHub 待推）里的
  processed/m4_mofa/p1_factor_sensitivity_v3.csv
  processed/m4_mofa/p1_lo_donor_stability_v3.csv
两表只有 `f1_top10` 列、无 view 标注，而实际取的是 **RNA view** 的 F1 权重。
F1 是 methylation-dominant 因子（METH 57.83% / RNA 0.0022%），其 RNA 权重是 2e-4 量级噪声，
因此在 RNA view 上算「F1 稳定性」属指标误用，且列出的 ACTR3/ARHGAP21… 会被误读为 F1 的 top 基因
（真正的 F1 top8 是 HABP2/SLC34A2/SPATS2L/SLC10A3/DAB2/MON1A/USP44/ZP3，见 Supplementary Table S6）。

与 _p1_core5_dualview.py 的区别
------------------------------
那个脚本用「哪个因子把 5 个基因排得最前」来找因子，不预设立场，但会挑到 RNA view 里的
随机因子（噪声里总有某个因子偶然含 ZP3），不适合直接当 F1 的稳定性指标。
本脚本严格用**因子对齐**（匈牙利匹配到存档 v3 权重）确定「这个模型里的 F1 是哪一列」，
再在两个 view 下分别报告 —— 这才是「F1 稳不稳」的正确问法。

基因集口径
----------
CORE5 = DNMT1, ZP3, ZP4, GDF9, RARRES1（与 Supplementary Table S5 同一套，便于逐行对照）。
Table S6 的 44-gene set 恢复度见 stability_final_v3.csv，两者不可混用。

输入
----
_revision_20261202/_audit_20261210/stability_all_factors_v3.npz
data/processed/m4_mofa/mofa_multiomics_weights_{METH,RNA}_v3.csv   (对齐参考)
data/processed/m4_mofa/p1_factor_sensitivity.csv                    (v2，Table S5 来源)
data/processed/m4_mofa/p1_lo_donor_stability.csv                    (v2，Table S5 来源)

输出
----
p1_factor_sensitivity_v3_corrected.csv
p1_lo_follicle_stage_stability_v3_corrected.csv
p1_stability_corrected_meta.json
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

_HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(_HERE)            # code/ 的上一级即仓库根
OUT = os.path.join(OUT, "processed", "m4_mofa")
MFA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "processed", "m4_mofa")
CORE5 = ["DNMT1", "ZP3", "ZP4", "GDF9", "RARRES1"]

z = np.load(f"{OUT}/stability_all_factors_v3.npz", allow_pickle=True)
genes = [str(g) for g in z["genes"]]
donors = [str(d) for d in z["donors"]]

REF = {
    "METH": pd.read_csv(f"{MFA}/mofa_multiomics_weights_METH_v3.csv", index_col=0),
    "RNA": pd.read_csv(f"{MFA}/mofa_multiomics_weights_RNA_v3.csv", index_col=0),
}
# 参考矩阵的行顺序必须与 npz 的 genes 一致，否则相关性无意义
for v, w in REF.items():
    assert list(w.index) == genes, f"{v} 参考权重行顺序与 npz genes 不一致"


def match_f1(Wmodel, view):
    """把模型列对齐到参考视图的 7 个因子，返回 F1 对应的列下标与相关强度。"""
    Wref = REF[view].values  # (G, 7)
    K = Wref.shape[1]
    C = np.zeros((K, Wmodel.shape[1]))
    for i in range(K):
        a = Wref[:, i]
        for j in range(Wmodel.shape[1]):
            b = Wmodel[:, j]
            C[i, j] = abs(np.corrcoef(a, b)[0, 1]) if (a.std() > 0 and b.std() > 0) else 0.0
    C = np.nan_to_num(C)
    ri, ci = linear_sum_assignment(-C)
    mp = {int(a): int(b) for a, b in zip(ri, ci)}
    q = {int(a): float(C[a, b]) for a, b in zip(ri, ci)}
    return mp.get(0), q.get(0, float("nan"))


def core5_stats(Wcol):
    s = pd.Series(np.abs(Wcol), index=genes).sort_values(ascending=False)
    top10 = list(s.head(10).index)
    ranks = {g: int(list(s.index).index(g)) + 1 for g in CORE5}
    return {
        "top10": top10,
        "recovered": sum(1 for g in CORE5 if g in top10),
        "ranks": ranks,
    }


runs = [("factor_number", 3, ""), ("factor_number", 5, ""), ("factor_number", 7, ""),
        ("factor_number", 9, ""),
        ("lofo", 7, "AF1"), ("lofo", 7, "AF2"), ("lofo", 7, "AF3"),
        ("lofo", 7, "AF4"), ("lofo", 7, "AF5")]

rows = []
detail = {}
for kind, nf, stage in runs:
    tag = f"{nf}f" if kind == "factor_number" else f"LO_{stage}"
    for view, key in [("METH", f"{tag}__Wmeth"), ("RNA", f"{tag}__Wrna")]:
        W = z[key]
        col, r = match_f1(W, view)
        st = core5_stats(W[:, col]) if col is not None and col < W.shape[1] else {
            "top10": [], "recovered": 0, "ranks": {}}
        n_cells = int(z[f"{tag}__Z"].shape[0])
        rows.append({
            "analysis": kind,
            "n_factors": nf,
            "excluded_stage": stage,
            "n_cells": n_cells,
            "view": view,
            "F1_model_column": (col + 1) if col is not None else None,  # 1-based，便于人读
            "F1_match_r": round(r, 6),
            "f1_top10": ";".join(st["top10"]),
            "core5_recovered": st["recovered"],
            "core5_total": len(CORE5),
        })
        detail[f"{tag}_{view}"] = {"F1_model_column_1based": (col + 1) if col is not None else None,
                                   "F1_match_r": r, "core5_ranks": st["ranks"]}

df = pd.DataFrame(rows)

fac = df[df.analysis == "factor_number"].copy()
fac_out = fac[["n_factors", "view", "F1_model_column", "F1_match_r",
               "f1_top10", "core5_recovered", "core5_total"]]
fac_out.to_csv(f"{OUT}/p1_factor_sensitivity_v3_corrected.csv", index=False)

lofo = df[df.analysis == "lofo"].copy()
lofo_out = lofo[["excluded_stage", "n_cells", "view", "F1_model_column", "F1_match_r",
                 "f1_top10", "core5_recovered", "core5_total"]]
lofo_out.to_csv(f"{OUT}/p1_lo_follicle_stage_stability_v3_corrected.csv", index=False)

# ---- 与 v2 表 / Table S5 对照 ----
v2_f = pd.read_csv(f"{MFA}/p1_factor_sensitivity.csv")
v2_l = pd.read_csv(f"{MFA}/p1_lo_donor_stability.csv")

print("=" * 92)
print("(A) 因子数敏感性 — 严格对齐后的 F1，双 view")
print(fac_out.to_string(index=False))
print()
print("(B) 逐个剔除卵泡期组 — 严格对齐后的 F1，双 view")
print(lofo_out.to_string(index=False))
print()
print("=" * 92)
print("(C) 与 v2 表（Supplementary Table S5 逐字来源）对照")
cmp = {"factor_number": [], "lofo": []}
for _, r in v2_f.iterrows():
    nf = int(r["n_factors"])
    a = fac_out[(fac_out.n_factors == nf) & (fac_out.view == "METH")].iloc[0]
    b = fac_out[(fac_out.n_factors == nf) & (fac_out.view == "RNA")].iloc[0]
    s = set(str(r["f1_top10"]).split(";"))
    cmp["factor_number"].append({
        "n_factors": nf, "v2_core5": int(r["core_f1_present"]),
        "METH_core5": int(a["core5_recovered"]), "RNA_core5": int(b["core5_recovered"]),
        "v2_vs_METH_top10": len(s & set(a["f1_top10"].split(";"))),
        "v2_vs_RNA_top10": len(s & set(b["f1_top10"].split(";")))})
    print(f"  {nf}f | v2 core5={int(r['core_f1_present'])} | METH core5={int(a['core5_recovered'])}"
          f" | RNA core5={int(b['core5_recovered'])}"
          f" | v2∩METH top10={len(s & set(a['f1_top10'].split(';')))}/10")

for _, r in v2_l.iterrows():
    st = r["excluded_donor"]
    a = lofo_out[(lofo_out.excluded_stage == st) & (lofo_out.view == "METH")].iloc[0]
    b = lofo_out[(lofo_out.excluded_stage == st) & (lofo_out.view == "RNA")].iloc[0]
    s = set(str(r["f1_top10"]).split(";"))
    cmp["lofo"].append({
        "excluded_stage": st, "v2_core5": int(r["core_f1_present"]),
        "METH_core5": int(a["core5_recovered"]), "RNA_core5": int(b["core5_recovered"]),
        "v2_vs_METH_top10": len(s & set(a["f1_top10"].split(";"))),
        "v2_vs_RNA_top10": len(s & set(b["f1_top10"].split(";")))})
    print(f"  -{st} | v2 core5={int(r['core_f1_present'])} | METH core5={int(a['core5_recovered'])}"
          f" | RNA core5={int(b['core5_recovered'])}"
          f" | v2∩METH top10={len(s & set(a['f1_top10'].split(';')))}/10")

meta = {
    "core5": CORE5,
    "reference_weights": "mofa_multiomics_weights_{METH,RNA}_v3.csv（行序已 assert 与 npz genes 一致）",
    "alignment": "匈牙利匹配（|corr|）把模型列映射到参考 7 因子，取 F1 对应列；不使用固定 index",
    "comparison_with_v2": cmp,
    "detail": detail,
    "interpretation": (
        "v2 表（Table S5 i/ii 来源）的 core5=5/5 来自 v2 模型的 METH-F1；"
        "v3 模型的 METH-F1 只剩 ZP3（core5=1/5），与正文 p22/p70 所述"
        "『only ZP3 of this set remains in the F1 top 44』一致。"
        "RNA view 的 core5 低值是 F1 的 RNA 权重近零（0.0022% 方差）所致，不构成生物学结论。"
    ),
}
with open(f"{OUT}/p1_stability_corrected_meta.json", "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=2, ensure_ascii=False)

print()
print("=" * 92)
print(meta["interpretation"])
print()
print("已写出 p1_factor_sensitivity_v3_corrected.csv / "
      "p1_lo_follicle_stage_stability_v3_corrected.csv / p1_stability_corrected_meta.json")
