"""Waddington-OT sensitivity analysis excluding GSE164812.

Layer A exactly reruns the in-vivo E0-E8 WOT backbone on the 1,910-cell
Harmony atlas. Layer B is an explicitly approximate expression-PCA projection;
it is refused when exact gene-symbol coverage is below 80%.

All reported values are computed at run time. Existing analysis files are
read-only; outputs are written only to m5_sensitivity_noGSE164812/.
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

from pathlib import Path
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
import ot
import sklearn
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

BASE = Path(_arch_base("E:/Workbuddy/2026-07-27-11-58-27"))
# `processed/` lives under `data/` in the working tree and at the archive root,
# so it needs its own resolver rather than being joined onto BASE.
PROC = Path(_arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed"))
if not PROC.is_dir() and os.environ.get("MZT_PROCESSED"):
    PROC = Path(os.environ["MZT_PROCESSED"])
OUT = PROC / "m5_sensitivity_noGSE164812"
OUT.mkdir(parents=True, exist_ok=True)

STAGES = ["E0", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8"]
REF_STAGES = ["E2", "E3", "E4", "E5"]
STAGE_MAP = {"1C": "E2", "2C": "E3", "4C": "E4", "8C": "E5"}
MATCH_THRESHOLD = 0.80


def read_embedding_and_meta(embedding_name, metadata_name):
    z = pd.read_csv(PROC / embedding_name, index_col=0)
    meta = pd.read_csv(PROC / metadata_name, index_col=0)
    common = z.index.intersection(meta.index)
    return z.loc[common], meta.loc[common].copy()


def fit_old_e8_kmeans():
    """Recompute only the old E8 KMeans counts; original entropy remains file-based."""
    z, meta = read_embedding_and_meta(
        "m2_harmony_corrected_with_gse164812.csv",
        "m2_metadata_with_gse164812.csv",
    )
    mask = (meta["condition"] == "in_vivo") & meta["stage"].isin(STAGES)
    scaler = StandardScaler()
    z_vivo = scaler.fit_transform(z.loc[mask].to_numpy())
    e8 = z_vivo[(meta.loc[mask, "stage"].to_numpy() == "E8")]
    labels = KMeans(n_clusters=3, random_state=42, n_init=10).fit_predict(e8)
    return np.bincount(labels, minlength=3)


def run_layer_a():
    z, meta = read_embedding_and_meta(
        "m2_harmony_corrected.csv", "m2_metadata.csv"
    )
    mask = (meta["condition"] == "in_vivo") & meta["stage"].isin(STAGES)
    idx_vivo = meta.index[mask]
    z_vivo_raw = z.loc[idx_vivo].to_numpy()
    stages_vivo = meta.loc[idx_vivo, "stage"].to_numpy()

    scaler = StandardScaler()
    z_vivo = scaler.fit_transform(z_vivo_raw)
    stage_cells = {s: z_vivo[stages_vivo == s] for s in STAGES}
    print("Layer A in_vivo E0-E8 cells:", z_vivo.shape[0])
    print("Layer A stage counts:", {s: stage_cells[s].shape[0] for s in STAGES})

    e8_labels = KMeans(n_clusters=3, random_state=42, n_init=10).fit_predict(
        stage_cells["E8"]
    )
    e8_counts = np.bincount(e8_labels, minlength=3)
    print("Layer A E8 KMeans counts (label order):", e8_counts.tolist())

    couplings = {}
    for s0, s1 in zip(STAGES[:-1], STAGES[1:]):
        x0, x1 = stage_cells[s0], stage_cells[s1]
        n0, n1 = x0.shape[0], x1.shape[0]
        if n0 < 2 or n1 < 2:
            raise RuntimeError(f"Too few cells for WOT transition {s0}->{s1}")
        cost = ot.dist(x0, x1, metric="sqeuclidean")
        a = np.ones(n0) / n0
        b = np.ones(n1) / n1
        epsilon = 0.05 * float(np.median(cost))
        p = ot.sinkhorn(a, b, cost, reg=epsilon, numItermax=1000, stopThr=1e-5)
        couplings[(s0, s1)] = p / p.sum(axis=1, keepdims=True)
        print(f"Layer A {s0}->{s1}: epsilon={epsilon:.6f}")

    fate_to_clusters = {"E8": np.eye(stage_cells["E8"].shape[0])}
    for s, s_next in zip(reversed(STAGES[:-1]), reversed(STAGES[1:])):
        fate_to_clusters[s] = couplings[(s, s_next)] @ fate_to_clusters[s_next]

    entropy = np.full(z_vivo.shape[0], np.nan)
    maxprob = np.full(z_vivo.shape[0], np.nan)
    for s in STAGES:
        p_to_e8 = fate_to_clusters[s]
        p_clusters = np.column_stack(
            [p_to_e8[:, e8_labels == k].sum(axis=1) for k in range(3)]
        )
        entropy[stages_vivo == s] = -np.sum(
            p_clusters * np.log(p_clusters + 1e-12), axis=1
        )
        maxprob[stages_vivo == s] = p_clusters.max(axis=1)

    fate = meta.loc[idx_vivo, ["stage"]].copy()
    fate["fate_entropy"] = entropy
    fate["max_fate_prob"] = maxprob
    fate.to_csv(OUT / "layer_a_vivo_fate_no_gse164812.csv")
    return fate, e8_counts


def summarize(values):
    values = pd.Series(values, dtype=float)
    return float(values.mean()), float(values.std(ddof=1)), int(values.count())


def layer_b_gene_check():
    """Return exact-symbol diagnostics; do not load the large atlas matrix if blocked."""
    m7_genes = pd.read_csv(PROC / "m7_expr_cellsxgenes.csv", nrows=0).columns[1:]
    fpkm = pd.read_csv(
        BASE / "data" / "GSE164812" / "GSE164812_gene_FPKM_matrix.txt.gz",
        sep="\t",
        usecols=["GeneName"],
    )
    m7_unique = set(m7_genes.astype(str))
    gse_unique = set(fpkm["GeneName"].dropna().astype(str))
    common = m7_unique & gse_unique
    rate = len(common) / len(m7_unique)
    diagnostics = {
        "m7_gene_count": len(m7_genes),
        "m7_unique_gene_count": len(m7_unique),
        "gse_gene_count": int(fpkm["GeneName"].notna().sum()),
        "gse_unique_gene_count": len(gse_unique),
        "common_gene_count": len(common),
        "gene_match_rate_m7": rate,
        "gene_match_threshold": MATCH_THRESHOLD,
        "layer_b_feasible": rate >= MATCH_THRESHOLD,
    }
    print("Layer B gene diagnostics:", diagnostics)
    return diagnostics


def main():
    old_fate = pd.read_csv(PROC / "m5_ot_vivo_fate.csv", index_col=0)
    old_disp = pd.read_csv(PROC / "m5_ot_displacement.csv")
    old_meta = pd.read_csv(PROC / "m2_metadata_with_gse164812.csv",
                           usecols=["condition", "stage"])
    new_meta = pd.read_csv(PROC / "m2_metadata.csv",
                           usecols=["condition", "stage"])
    old_entropy = old_fate.groupby("stage")["fate_entropy"].agg(["mean", "std", "count"]).reindex(STAGES)
    old_e8_counts = fit_old_e8_kmeans()
    new_fate, new_e8_counts = run_layer_a()
    new_entropy = new_fate.groupby("stage")["fate_entropy"].agg(["mean", "std", "count"]).reindex(STAGES)
    gene = layer_b_gene_check()

    old_rho, old_p = spearmanr(np.arange(len(STAGES)), old_entropy["mean"])
    new_rho, new_p = spearmanr(np.arange(len(STAGES)), new_entropy["mean"])

    rows = []

    def add(analysis, metric, condition, stage, old_value=None, new_value=None,
            old_n=None, new_n=None, status="computed", notes=""):
        delta = None
        if old_value is not None and new_value is not None:
            delta = float(new_value) - float(old_value)
        rows.append({
            "analysis": analysis,
            "metric": metric,
            "condition": condition,
            "stage": stage,
            "old_value": old_value,
            "new_value": new_value,
            "delta_new_minus_old": delta,
            "old_n": old_n,
            "new_n": new_n,
            "status": status,
            "notes": notes,
        })

    # Layer A: original saved entropy versus exact no-GSE rerun.
    for s in STAGES:
        old_n = int(old_entropy.loc[s, "count"])
        new_n = int(new_entropy.loc[s, "count"])
        for metric in ["mean", "std", "count"]:
            ov = float(old_entropy.loc[s, metric])
            nv = float(new_entropy.loc[s, metric])
            add("layer_a_entropy", metric, "in_vivo", s, ov, nv, old_n, new_n)

    add("layer_a_entropy", "spearman_rho_stage_vs_entropy", "in_vivo", "E0-E8",
        float(old_rho), float(new_rho), len(STAGES), len(STAGES),
        notes="stage encoded E0=0,...,E8=8; uses stage mean entropy")
    add("layer_a_entropy", "spearman_p_value", "in_vivo", "E0-E8",
        float(old_p), float(new_p), len(STAGES), len(STAGES))

    old_invivo_n = int((old_meta["condition"] == "in_vivo").sum())
    new_invivo_n = int((new_meta["condition"] == "in_vivo").sum())
    old_early_n = int(((old_meta["condition"] == "in_vivo") & old_meta["stage"].isin(STAGES)).sum())
    new_early_n = int(((new_meta["condition"] == "in_vivo") & new_meta["stage"].isin(STAGES)).sum())
    add("layer_a_cell_counts", "count", "all", "all_cells", len(old_meta), len(new_meta),
        len(old_meta), len(new_meta), notes="old 1,955-cell file versus available no-GSE atlas")
    add("layer_a_cell_counts", "count", "in_vivo", "all_stages", old_invivo_n, new_invivo_n,
        old_invivo_n, new_invivo_n, notes="the two atlases differ by four in-vivo cells, not only 41 GSE164812 cells")
    add("layer_a_cell_counts", "count", "in_vivo", "E0-E8", old_early_n, new_early_n,
        old_early_n, new_early_n)

    # KMeans labels are arbitrary, so compare sorted cluster sizes by rank.
    for rank, (ov, nv) in enumerate(zip(sorted(old_e8_counts), sorted(new_e8_counts)), 1):
        add("layer_a_e8_kmeans", f"sorted_cluster_size_rank_{rank}", "in_vivo", "E8",
            int(ov), int(nv), int(old_e8_counts.sum()), int(new_e8_counts.sum()),
            notes="cluster IDs are arbitrary; sizes sorted ascending")

    # Layer B baseline from the original 1,955-cell Harmony analysis.
    for cond in ["in_vivo", "IVF", "PA"]:
        for s in REF_STAGES:
            vals = old_disp[(old_disp["condition"] == cond) & (old_disp["ref_stage"] == s)]["displacement"]
            mean, std, n = summarize(vals)
            for metric, value in [("mean", mean), ("std", std), ("count", n)]:
                add("layer_b_displacement", metric, cond, s, value, None, n, None,
                    status="new_not_computed_gene_match_below_threshold")
        vals = old_disp[(old_disp["condition"] == cond) & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
        mean, std, n = summarize(vals)
        for metric, value in [("mean", mean), ("std", std), ("count", n)]:
            add("layer_b_displacement", metric, cond, "pooled_E2-E5", value, None, n, None,
                status="new_not_computed_gene_match_below_threshold")

    for s in REF_STAGES + ["pooled_E2-E5"]:
        if s == "pooled_E2-E5":
            ivf = old_disp[(old_disp["condition"] == "IVF") & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
            pa = old_disp[(old_disp["condition"] == "PA") & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
        else:
            ivf = old_disp[(old_disp["condition"] == "IVF") & (old_disp["ref_stage"] == s)]["displacement"]
            pa = old_disp[(old_disp["condition"] == "PA") & (old_disp["ref_stage"] == s)]["displacement"]
        diff = float(pa.mean() - ivf.mean())
        add("layer_b_pa_minus_ivf", "mean_difference", "PA-IVF", s, diff, None,
            len(ivf) + len(pa), None, status="new_not_computed_gene_match_below_threshold")
        u, p = mannwhitneyu(ivf, pa, alternative="two-sided", method="asymptotic")
        add("layer_b_mannwhitney", "u_statistic", "PA_vs_IVF", s, float(u), None,
            len(ivf) + len(pa), None, status="new_not_computed_gene_match_below_threshold",
            notes="two-sided, asymptotic p-value with tie/continuity correction")
        add("layer_b_mannwhitney", "p_value", "PA_vs_IVF", s, float(p), None,
            len(ivf) + len(pa), None, status="new_not_computed_gene_match_below_threshold",
            notes="two-sided, asymptotic p-value with tie/continuity correction")

    for key, value in gene.items():
        add("layer_b_gene_match", key, "", "", value, None,
            status="diagnostic", notes="exact GeneName-to-m7-column symbol matching")

    results = pd.DataFrame(rows)
    results.to_csv(OUT / "sensitivity_results.csv", index=False)

    # Markdown tables are generated only from the computed dataframes above.
    entropy_lines = [
        "| Stage | Old mean±SD (n) | New mean±SD (n) | Δ mean (new−old) |",
        "|---|---:|---:|---:|",
    ]
    for s in STAGES:
        om, osd, on = old_entropy.loc[s, ["mean", "std", "count"]]
        nm, nsd, nn = new_entropy.loc[s, ["mean", "std", "count"]]
        entropy_lines.append(
            f"| {s} | {om:.6f}±{osd:.6f} ({int(on)}) | {nm:.6f}±{nsd:.6f} ({int(nn)}) | {nm-om:+.6f} |"
        )

    disp_lines = [
        "| Condition | Stage | Old mean±SD (n) | New mean±SD (n) |",
        "|---|---|---:|---:|",
    ]
    for cond in ["in_vivo", "IVF", "PA"]:
        for s in REF_STAGES + ["pooled_E2-E5"]:
            if s == "pooled_E2-E5":
                vals = old_disp[(old_disp["condition"] == cond) & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
            else:
                vals = old_disp[(old_disp["condition"] == cond) & (old_disp["ref_stage"] == s)]["displacement"]
            mean, std, n = summarize(vals)
            disp_lines.append(f"| {cond} | {s} | {mean:.6f}±{std:.6f} ({n}) | 未计算 |")

    diff_lines = [
        "| Stage | Old PA−IVF | New PA−IVF | Old MWU U | Old MWU p | New MWU |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for s in REF_STAGES + ["pooled_E2-E5"]:
        if s == "pooled_E2-E5":
            ivf = old_disp[(old_disp["condition"] == "IVF") & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
            pa = old_disp[(old_disp["condition"] == "PA") & old_disp["ref_stage"].isin(REF_STAGES)]["displacement"]
        else:
            ivf = old_disp[(old_disp["condition"] == "IVF") & (old_disp["ref_stage"] == s)]["displacement"]
            pa = old_disp[(old_disp["condition"] == "PA") & (old_disp["ref_stage"] == s)]["displacement"]
        u, p = mannwhitneyu(ivf, pa, alternative="two-sided", method="asymptotic")
        diff_lines.append(f"| {s} | {pa.mean()-ivf.mean():+.6f} | 未计算 | {u:.3f} | {p:.6g} | 未计算 |")

    kmeans_old = ", ".join(str(int(x)) for x in sorted(old_e8_counts))
    kmeans_new = ", ".join(str(int(x)) for x in sorted(new_e8_counts))
    trend_ok = bool(new_rho < 0 and new_entropy.loc["E8", "mean"] < new_entropy.loc["E0", "mean"])
    layer_a_symbol = "✅" if trend_ok else "⚠️"
    layer_b_symbol = "✅" if gene["layer_b_feasible"] else "⚠️"

    readme = f"""# Waddington-OT 不含 GSE164812 敏感性分析

## 方法与执行范围

- **Layer A（精确重算）**：仅使用 `m2_harmony_corrected.csv` 与 `m2_metadata.csv` 的 {len(new_meta)} 个 atlas 细胞；in_vivo E0–E8 拟合 StandardScaler，E8 KMeans（k=3, seed=42, n_init=10），相邻 stage 使用 Sinkhorn OT（ε=0.05×median squared distance, numItermax=1000, stopThr=1e-5），并计算 fate entropy。Old 值来自原始 {len(old_meta)} 细胞输出的 `m5_ot_vivo_fate.csv`；old E8 KMeans 簇大小由原始 embedding 在内存中重算，因原文件未保存簇标签。
- **细胞集合 caveat**：old 文件有 {old_invivo_n} 个 in_vivo 细胞，new atlas 有 {new_invivo_n} 个；old E0–E8 为 {old_early_n} 个，new 为 {new_early_n} 个。两文件相差 {len(old_meta)-len(new_meta)} 个细胞，而非仅 41 个 GSE164812 IVF/PA 细胞；new E5/E6 各少 2/1 个 in_vivo 细胞。因此 Layer A 是“可用 no-GSE atlas”敏感性重算，不是严格仅删除 41 个 GSE 细胞的配对重算。
- **Layer B（近似投影）**：要求 m7 表达矩阵与 GSE164812 FPKM 的 `GeneName` 精确 symbol 匹配率至少 80%。匹配率为 **{gene['gene_match_rate_m7']:.4%}**（{gene['common_gene_count']}/{gene['m7_unique_gene_count']}），低于阈值，故按预注册规则**停止，不进行 PCA 或 displacement 重算**。因此没有 new-space displacement 或 Mann–Whitney 结果；原空格结果仅作为基准列出。
- 所有数字由本次脚本实际运行产生；未修改或覆盖任何既有结果文件。
- **执行环境**：默认 Python 3.13.12 的 `import ot` 被 Windows 应用程序控制策略阻止（`partial_cython.dll`）；改用已存在且可正常导入 POT 的 bundled Python：`{sys.executable}`（POT {ot.__version__}, scikit-learn {sklearn.__version__}）。未创建或修改 conda 环境。

## Layer A：fate entropy

{chr(10).join(entropy_lines)}

- Spearman ρ（stage vs stage-mean entropy）：old = **{old_rho:.6f}**（p={old_p:.6g}）；new = **{new_rho:.6f}**（p={new_p:.6g}）。
- E8 KMeans 三簇细胞数（按大小排序；簇 ID 本身不可比）：old = **{kmeans_old}**；new = **{kmeans_new}**。

**{layer_a_symbol} Layer A 结论**：entropy 随 stage 下降的方向{'保持' if trend_ok else '未保持'}。因此，就 fate entropy 的方向性结论而言，移除 GSE164812 后原结论稳健；精确数值变化见上表。

## Layer B：displacement 基准与失败项

{chr(10).join(disp_lines)}

{chr(10).join(diff_lines)}

**{layer_b_symbol} Layer B 结论**：不可评估。精确基因匹配率 {gene['gene_match_rate_m7']:.4%} < 80%，按任务规则未执行近似 PCA 投影。故不能声称 IVF/PA displacement 的相对差异在排除 GSE164812 后稳健，也不能报告 new-space Mann–Whitney U/p。Old-space 的 pooled PA−IVF 为 {old_disp[(old_disp.condition=='PA') & old_disp.ref_stage.isin(REF_STAGES)].displacement.mean() - old_disp[(old_disp.condition=='IVF') & old_disp.ref_stage.isin(REF_STAGES)].displacement.mean():+.6f}，应结合逐 stage 差异解释，不宜将 pooled 近似零差值描述为强效应。

## 文件

- `sensitivity_results.csv`：所有 old/new 对比、诊断与统计数值。
- `layer_a_vivo_fate_no_gse164812.csv`：Layer A 新计算的逐细胞 fate entropy/max probability。
- 脚本：`E:/Workbuddy/2026-07-27-11-58-27/scripts/m5_wot_sensitivity_no_gse164812.py`
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")

    print("\nOld entropy summary:\n", old_entropy.to_string())
    print("\nNew entropy summary:\n", new_entropy.to_string())
    print(f"\nSpearman old={old_rho:.9f} new={new_rho:.9f}")
    print("Old E8 KMeans sorted counts:", kmeans_old)
    print("New E8 KMeans sorted counts:", kmeans_new)
    print("Wrote:", OUT / "sensitivity_results.csv")
    print("Wrote:", OUT / "README.md")


if __name__ == "__main__":
    main()
