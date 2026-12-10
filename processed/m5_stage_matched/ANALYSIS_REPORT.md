# 受限分期匹配 OT displacement 分析（R2.3 回应数据）

**脚本**: `scripts/m5b_stage_matched_displacement.py` · **seed=42**
**版本**: v2（2026-12-03 审计修复版）。v1（2026-12-02）的 embryo 归属解析存在 bug（见下），本版已修复并全部重算。

## ⚠️ v1 → v2 变更记录（独立审计发现）
独立审计（2026-12-03）发现 v1 的 `embryo_of()` 恒走 `len(parts)==2` 分支：IVF/PA 细胞名形如
`'IVF 2-cell-1-1'`（空格仅分隔条件与期段），v1 把**每个裂球当作独立胚胎**，所谓"胚胎级置换"
实为细胞级伪重复。v2 修复内容：
1. 正确解析胚胎号（`2-cell-1-2` → 胚胎 1 裂球 2；`1-cell-3` → 胚胎 3）
2. in_vivo 按 metadata 行序恢复 donor 身份（图谱中最细可用聚类单元；donor 含多胚胎，属保守聚类）
3. bootstrap 改为按胚胎/donor 聚类重采样
4. IVF vs PA 置换改为**精确枚举**（3v3 / 6v6 全排列）

## 背景
Fig 9B 将体外 1C/2C/4C/8C 映射到 in-vivo 图谱 E2/E3/E4/E5。审稿人 R2 指出：参考图谱的 E4–E5 对应桑葚胚，而体外细胞是 1–8 卵裂球期，E4/E5 映射并非严格分期匹配。本分析将比较限制在严格可比阶段：**1-cell→E2、2-cell→E3**，重估 displacement。

## 数据来源
`data/processed/m5_ot_displacement.csv`（原 m5_waddington_ot.py 产出，per-cell displacement，标准化 Harmony 空间平均欧氏距离）。受限分析为该文件的严格子集，未重跑 OT 耦合（映射对象与参考分布不变）。

## 样本结构（v2 修正后）
- IVF：E2（1-cell）3 胚胎 ×1 裂球；E3（2-cell）3 胚胎 ×2 裂球 → 合并 6 胚胎/9 细胞
- PA：同构 → 6 胚胎/9 细胞
- in vivo：E2 16 细胞/2 donors；E3 96 细胞/3 donors（合并 4 donors）

## 结果（v2，胚胎/donor 级）

### 严格分期匹配汇总（细胞水平均值 + 聚类 bootstrap 95% CI）
| 条件 | E2 (1-cell) | E3 (2-cell) |
|---|---|---|
| IVF | 13.84 (n=3 胚胎) | 9.16 (n=3 胚胎) |
| PA | 13.28 (n=3 胚胎) | 10.26 (n=3 胚胎) |
| in vivo | 10.46 (2 donors) | 10.33 (3 donors) |

### 置换检验（IVF vs PA：精确枚举全排列；vs in vivo：donor 级 10,000 次）
| 比较 | obs_diff | p | 结论 |
|---|---|---|---|
| IVF vs PA（胚胎，E2+E3，6v6） | −0.27 | **0.812** | 不显著 |
| IVF vs PA（胚胎，E2，3v3） | +0.55 | 0.700 | 不显著 |
| IVF vs PA（胚胎，E3，3v3） | −1.10 | 0.200 | 不显著 |
| IVF vs in vivo（胚胎 vs donor） | +0.31 | 0.837 | 不显著 |
| PA vs in vivo（胚胎 vs donor） | +0.58 | 0.587 | 不显著 |

v1 的 E3 "名义趋势 p=0.069" 系细胞级伪重复产物，v2 下 E3 p=0.20，**趋势不复存在**。

## 诚实结论（v2）
1. **严格分期匹配下，胚胎级检验无法检出 IVF 与 PA 的 displacement 差异**（合并 p=0.812）。
2. **效能受限声明**：每条件每期仅 3 个胚胎（3v3 精确置换最小可达 p=0.10），本分析效能不足以检出中等以下效应；"不显著"应理解为"未能检出"，不等于"无差异"。
3. **原稿 E2–E5 合并信号主要由非分期匹配的 E4/E5 映射驱动**（此结论不变）：E4/E5 的 in-vivo 参考分布本身位移低，把体外 4C/8C 映射过去放大了组间差。
4. 原文 "displaces cells from the physiological trajectory" 在严格匹配下未获支持，措辞弱化维持 v1 方向。

## 输出文件（data/processed/m5_stage_matched/）
- `displacement_strict_stage_matched.csv` — per-cell 受限明细（含修正后 embryo/donor 归属）
- `strict_stage_summary.csv` — 细胞水平均值 + 聚类 bootstrap 95% CI（含 n_embryos_or_donors 列）
- `embryo_level_summary.csv` — 胚胎水平汇总
- `test_statistics.csv` — 全部置换检验统计量（全为胚胎/donor 级）
- `excluded_E4_E5_mappings.csv` — 被排除映射的透明化记录
- `fig_stage_matched_displacement.png/.svg` — 补充图（A: 严格匹配箱线；B: 胚胎水平）
