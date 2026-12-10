# -*- coding: utf-8 -*-
"""
方案 B：经典 ZGA TF 在 IVF vs PA 各期的差异表达（GSE164812，42 胚胎）
两个互补矩阵（同一批样本 SRR13435640-13435681，treatment x stage 来自 _ready_meta.tsv）:
  (1) Ensembl 113 注释（stranded 定量, log 尺度矩阵 _ready_expr.tsv）
      -> 有 KLF4/KLF17/TBX3/TFAP2C/TDG/RSRP1/TEAD4/YAP1/WWTR1/NANOG/SOX2/CDX2/ELF5/LIN28A/B/NOBOX
      -> 缺 DUXA/OBOX/LEUTX/ZSCAN4/POU5F1（已知 Sscrofa11.1.113 注释限制）
  (2) T2T (ACSBR0) 注释 raw counts（ZGA_gene_matrix.tsv, 2026-08-24-13-07-47/t2t_results）
      -> 有 DUXA_like/DUXB/DUX4_like/ZSCAN4/POU5F1/TBX3/KLF4/LIN28A
统计: 每基因 x 每期(1C/2C/4C/8C) IVF vs PA 双侧 Mann-Whitney U + BH FDR（全基因x期组合内校正）
输出: _revision_20261202/zga_tf_ivf_pa_v3/
红线: 全量 42 胚胎真实数据; 所有 P 值由本脚本存盘结果支持。
"""
import csv, math, json, os
from collections import Counter

# ---------- 路径 ----------
READY = r"E:\Workbuddy\小布ZA 分析\research\pig_zga_causal\data\GSE164812"
T2T   = r"E:\Workbuddy\2026-08-24-13-07-47\t2t_results\ZGA_gene_matrix.tsv"
OUT   = r"E:\Workbuddy\2026-07-27-11-58-27\_revision_20261202\zga_tf_ivf_pa_v3"
os.makedirs(OUT, exist_ok=True)

# ---------- 元数据 ----------
meta = {}
with open(os.path.join(READY, "_ready_meta.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        meta[r["run_accession"]] = (r["treatment"], r["stage"])
STAGES = ["1C", "2C", "4C", "8C"]

# ---------- Ensembl 113 部分 ----------
# gene_id -> symbol（来自 GTF 精确匹配 + tf_list_used_symbols.txt）
ENSEMBL_TARGETS = {
    "ENSSSCG00000005437": "KLF4",
    "ENSSSCG00000046815": "KLF17",
    "ENSSSCG00000009865": "TBX3",
    "ENSSSCG00000000736": "TEAD4",
    "ENSSSCG00000031429": "YAP1",
    "ENSSSCG00000037430": "WWTR1",
    "ENSSSCG00000007499": "TFAP2C",
    "ENSSSCG00000056928": "TDG",
    "ENSSSCG00000032613": "SNAI1",
    "ENSSSCG00000045697": "RSRP1",
    "ENSSSCG00000013301": "ELF5",
    "ENSSSCG00000009316": "CDX2",
    "ENSSSCG00000040403": "NANOG",
    "ENSSSCG00000062993": "SOX2",
    "ENSSSCG00000003557": "LIN28A",
    "ENSSSCG00000052732": "LIN28B",
    "ENSSSCG00000024977": "NOBOX",
}

def mannwhitney_u(x, y):
    """双侧 Mann-Whitney U（正态近似，带并列校正）; 返回 (U, p)"""
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    allv = [(v, 0) for v in x] + [(v, 1) for v in y]
    allv.sort(key=lambda t: t[0])
    # 平均秩 + 并列计数
    ranks = [0.0] * len(allv)
    tie_terms = []
    i = 0
    R1 = 0.0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        avg_rank = (i + j - 1) / 2 + 1
        t = j - i
        if t > 1:
            tie_terms.append(t ** 3 - t)
        for k in range(i, j):
            ranks[k] = avg_rank
            if allv[k][1] == 0:
                R1 += avg_rank
        i = j
    U1 = R1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    N = n1 + n2
    sigma = math.sqrt(n1 * n2 / 12 * ((N + 1) - sum(tie_terms) / (N * (N - 1)))) if N > 1 and len(tie_terms) < N else 0.0
    if sigma == 0:
        p = 1.0
    else:
        z = (U1 - mu) / sigma
        p = 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
    return U1, min(max(p, 0.0), 1.0)

def bh_fdr(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = pvals[idx] * n / rank
        prev = min(prev, val)
        q[idx] = min(prev, 1.0)
    return q

def run_matrix(mat_iter, targets, source_name, value_note):
    """mat_iter: 迭代器产出 (gene_key, {srr: value}); targets: key->symbol"""
    gene_vals = {k: {} for k in targets}
    found = set()
    for gk, vals in mat_iter:
        if gk in targets:
            found.add(gk)
            gene_vals[gk] = vals
    missing = set(targets) - found
    # 组装统计
    rows = []
    for gk, sym in targets.items():
        if gk not in found:
            rows.append({"source": source_name, "gene_id": gk, "symbol": sym,
                         "note": "not in matrix"}); continue
        for st in STAGES:
            ivf = [v for s, (tr, sg) in meta.items() if tr == "IVF" and sg == st and s in gene_vals[gk] for v in [gene_vals[gk][s]]]
            pa  = [v for s, (tr, sg) in meta.items() if tr == "PA"  and sg == st and s in gene_vals[gk] for v in [gene_vals[gk][s]]]
            if not ivf or not pa:
                continue
            U, p = mannwhitney_u(ivf, pa)
            rows.append({
                "source": source_name, "gene_id": gk, "symbol": sym,
                "stage": st, "n_IVF": len(ivf), "n_PA": len(pa),
                "mean_IVF": sum(ivf) / len(ivf), "mean_PA": sum(pa) / len(pa),
                "diff_IVF_minus_PA": sum(ivf) / len(ivf) - sum(pa) / len(pa),
                "U": U, "p_mwu": p,
                "values_IVF": ";".join(f"{v:.4f}" for v in ivf),
                "values_PA": ";".join(f"{v:.4f}" for v in pa),
                "note": value_note,
            })
    # BH FDR over all gene x stage tests
    test_idx = [i for i, r in enumerate(rows) if "p_mwu" in r]
    qs = bh_fdr([rows[i]["p_mwu"] for i in test_idx])
    for i, q in zip(test_idx, qs):
        rows[i]["FDR_BH"] = q
    return rows, missing

def ensembl_iter():
    with open(os.path.join(READY, "_ready_expr.tsv")) as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        samples = hdr[1:]
        for row in rd:
            gk = row[0].strip()
            if gk in ENSEMBL_TARGETS:
                yield gk, {s: float(v) for s, v in zip(samples, row[1:])}

def t2t_iter():
    # T2T raw counts -> log2(CPM+1)
    with open(T2T, encoding="utf-8-sig") as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        samples = hdr[2:]
        for row in rd:
            gk = row[0]  # symbol (e.g. DUXA_like)
            counts = [float(v) for v in row[2:]]
            total = sum(counts)
            vals = {}
            for s, c in zip(samples, counts):
                cpm = c / total * 1e6 if total > 0 else 0.0
                vals[s] = math.log2(cpm + 1)
            yield gk, vals

T2T_TARGETS = {  # symbol -> 同名
    "DUXA_like": "DUXA_like", "DUXB": "DUXB", "DUX4_like": "DUX4_like",
    "ZSCAN4": "ZSCAN4", "POU5F1": "POU5F1", "TBX3": "TBX3(T2T)",
    "KLF4": "KLF4(T2T)", "LIN28A": "LIN28A(T2T)",
}

rows_e, miss_e = run_matrix(ensembl_iter(), ENSEMBL_TARGETS, "Ensembl113_logExpr", "log-normalized expression (_ready_expr.tsv)")
rows_t, miss_t = run_matrix(t2t_iter(), T2T_TARGETS, "T2T_ACSBR0_log2CPM", "log2(CPM+1) from T2T raw counts (ZGA_gene_matrix.tsv)")

all_rows = rows_e + rows_t

# ---------- 写结果 ----------
cols = ["source","gene_id","symbol","stage","n_IVF","n_PA","mean_IVF","mean_PA",
        "diff_IVF_minus_PA","U","p_mwu","FDR_BH","values_IVF","values_PA","note"]
with open(os.path.join(OUT, "zga_tf_ivf_pa_all_tests_v3.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    for r in all_rows:
        w.writerow({c: r.get(c, "") for c in cols})

# 摘要 JSON（含输入路径、样本构成、缺失基因）
summary = {
    "n_embryos": len(meta),
    "design": {f"{tr}_{st}": n for (tr, st), n in Counter((tr, st) for tr, st in meta.values()).items()},
    "ensemble113_missing_classic_ZGA": sorted(miss_e),
    "t2t_missing": sorted(miss_t),
    "inputs": {"ensembl_expr": os.path.join(READY, "_ready_expr.tsv"),
               "meta": os.path.join(READY, "_ready_meta.tsv"),
               "t2t_counts": T2T},
    "test": "two-sided Mann-Whitney U per gene x stage, IVF vs PA; BH-FDR over all tests",
    "n_tests": sum(1 for r in all_rows if "p_mwu" in r),
}
with open(os.path.join(OUT, "zga_tf_ivf_pa_summary_v3.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=1, ensure_ascii=False)

# 终端摘要：4C 重点
print(f"n_embryos={len(meta)}  n_tests={summary['n_tests']}")
print(f"Ensembl113 missing in matrix: {sorted(miss_e) or 'none'}")
print(f"T2T missing: {sorted(miss_t) or 'none'}")
print("\n=== 4C IVF vs PA（重点期）===")
print(f"{'source':22s}{'symbol':12s}{'mean_IVF':>9s}{'mean_PA':>9s}{'diff':>8s}{'p_mwu':>10s}{'FDR':>9s}")
for r in all_rows:
    if "p_mwu" in r and r["stage"] == "4C":
        print(f"{r['source']:22s}{r['symbol']:12s}{r['mean_IVF']:9.3f}{r['mean_PA']:9.3f}"
              f"{r['diff_IVF_minus_PA']:8.3f}{r['p_mwu']:10.4f}{r['FDR_BH']:9.4f}")
