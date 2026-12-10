# v3 F1 基因集 CpG 覆盖分析重算报告（2026-12-03）

## 0. 口径与数据来源

- **v3 F1 基因集**：`data/processed/m4_mofa/geneset_test/Table_S4_gene_set_membership_v3.csv`，筛选 `factor == "F1" & view == "METH"`，按 `rank` 排序取 44 个基因（列名 `gene`，为 gene symbol）。
- **v2 对照基因集**：`manuscript/submission/tables/Table_S1_cpg_stats.csv` 的 41 个 `gene_name`。
- **复用的存盘中间产物**（原始 CGmap 已删除，未重新下载/解析）：
  - `per_gene_cpg_stats.csv`：34,151 行，每基因 `mean_promoter_ncpg`（≥1 read 的 promoter CpG 数）与 `samples_with_data`。
  - `cpg_depth_raw.tsv`：28,739 基因的 ≥1x / ≥5x / ≥10x CpG 计数（由 3 个 CGmap 汇总）。
  - `rna_view_for_mofa.csv`：GV 卵母细胞平均表达；`pig_genes.gtf.gz` → 合并外显子跨度基因长度。
- **基因长度 GTF**：原始 `data/raw/pig_genes.gtf.gz` 已删除，改用 `data/reference/Sus_scrofa.Sscrofa11.1.113.gtf.gz`（Ensembl release 113）。依据：v2 结果生成于 2026-08-25，而 `withZGA`（08-29 09:38）与 `NCBI`（08-29 09:31）版本均在其后，不可能为原始文件；113 版是当时唯一存在的 Ensembl GTF。
- **计算脚本**：`scripts/cpg_v3_recompute.py`，v2 复现校验 + v3 全指标重算一体。

## 1. v2 口径复现校验（1000 permutations, seed=42, 原版采样逻辑）

| 指标 | 本次复现 | v2 存档目标 | 状态 |
|---|---|---|---|
| F1 median informative CpG | 102.02 | 102.02 | 完全一致 |
| 全基因组背景 median (IQR) | 31.52 (10.59–84.16) | 31.5 (10.6–84.2) | 一致 |
| GV 表达背景 median | 69.69 | 69.69 | 完全一致 |
| Mann-Whitney U P（F1 vs GV 背景） | 0.1106 | 0.11 | 一致 |
| F1 CpG density per kb | 28.92 | 28.9 | 完全一致 |
| 背景 CpG density per kb | 17.32 | 17.2 | 微小偏差 |
| density MWU P | 0.00701 | 0.00710 | 微小偏差 |
| matched 背景 median | 69.09 | 70.11 | 轻微偏差 |
| matched permutation P | 0.01798 | 0.014985 | 轻微偏差（18/1001 vs 15/1001） |

说明：F1 侧全部核心数字（median、MWU P、F1 density）精确复现；背景侧 density 与 matched permutation 存在轻微偏差，推断源于 GTF 版本替代后少数背景基因长度分箱差异或 pandas/numpy 版本差异。v3 数字由同一脚本同一管线计算，与 v2 结果可比。

## 2. v3 F1 CpG 覆盖全套数字 vs v2 对照

| 指标 | v2（F1 = 41 基因） | v3（F1 = 44 基因，43 个有 CpG 数据） |
|---|---|---|
| F1 promoter CpG 中位数 (IQR) | **102.0 (45.9–161.1)** | **85.3 (24.9–121.6)** |
| F1 全基因范围 | 1.0（RPIA）– 287.4（ATXN2） | **1.3（TRAPPC2L）– 278.4（ACOT7）** |
| 核心代表基因范围（稿件原口径） | 9（ZP4）– 161（DNMT1） | 见第 3 节锚基因变化 |
| 全基因组背景 中位数 (IQR) | 31.5 (10.6–84.2)，n=34,151 | 31.5 (10.6–84.2)，n=34,151（不变） |
| GV 卵母细胞表达背景 中位数 | 69.7 | 69.8 |
| expression+length matched 背景 中位数 | 70.1（1000 perm） | 73.4（10,000 perm, seed=42） |
| Mann-Whitney U P（F1 vs GV 背景） | 0.11 | **0.837** |
| expression+length matched permutation P | 0.015（1000 perm） | **0.2616**（10,000 perm, seed=42） |
| promoter CpG density per kb（F1 vs GV 背景） | 28.9 vs 17.2 | **23.3 vs 17.5** |
| density MWU P | 0.007 | **0.945** |
| ≥5-read 保留 | 172/752 (22.9%)；mean 4.2/gene；27/41 基因 ≤5 | **325/1119 (29.0%)；mean 7.6/gene；25/43 基因 ≤5** |
| ≥10-read 保留 | 83/752 (11.0%)；mean 2.0/gene | **169/1119 (15.1%)；mean 3.9/gene** |
| 检出 CGmap 文件数 | 44/44 基因 | 43/44 基因（APP 无 CpG 统计行） |
| Spearman（CpG vs 表达 / 长度） | r=0.021 / 0.073 | r=0.021 / 0.073（背景侧不变） |

**关键结论变化**：v2 中 F1 基因相对 GV 表达背景具有更高的 promoter CpG 覆盖与密度，且 expression+length matched permutation 显著（p=0.015）。在 v3 F1/METH top44 基因集下，F1 中位 CpG 数（85.3）虽仍高于全基因组背景（31.5），但与 GV 表达背景（69.8）接近，**MWU p=0.837、matched permutation p=0.2616、density p=0.945，三者均不显著**。这是基因集替换带来的实质性结论变化，需在 Fig 8 与 Table S8 中如实反映。

## 3. 旧锚基因是否仍在 v3 F1 中，及其 CpG 数

v2 的五个代表锚基因（DNMT1 / ZP3 / ZP4 / GDF9 / RARRES1）中，**仅 ZP3 保留在 v3 F1（rank 8）**，其余四个均不在 v3 F1 中。它们的 CpG 数来自存盘 `per_gene_cpg_stats.csv` / `cpg_depth_raw.tsv`（未随基因集改变，作为背景基因仍保留原值）。

| 基因 | 在 v3 F1？ | Ensembl ID | mean informative CpG (≥1x) | ≥1x | ≥5x | ≥10x |
|---|---|---|---|---|---|---|
| DNMT1 | 否 | ENSSSCG00000013659 | 161.1 | 23 | 1 | 1 |
| ZP3 | **是（rank 8）** | ENSSSCG00000007691 | 114.7 | 19 | 6 | 6 |
| ZP4 | 否 | ENSSSCG00000010141 | 9.0 | 2 | 0 | 0 |
| GDF9 | 否 | ENSSSCG00000014288 | 84.0 | 5 | 0 | 0 |
| RARRES1 | 否 | ENSSSCG00000028623 | 152.1 | 9 | 3 | 2 |
| APP | 是（rank 20） | ENSSSCG00000012022 | **无数据** | — | — | — |

补充：
- APP 虽在 v3 F1 中（rank 20），但其 Ensembl ID `ENSSSCG00000012022` 在 GTF 中存在，却**不在** `per_gene_cpg_stats.csv`（34,151 行）中，因此无 promoter CpG 统计。这是 44 个 v3 F1 基因中仅 43 个进入分析的原因；已如实记录，未估算或填充数字。
- v2 稿件中的 "核心五基因范围 9（ZP4）–161（DNMT1）" 对应的两个锚基因已不在 v3 F1，故 v3 Table S8 改用 **F1 全基因范围 1（TRAPPC2L）–278（ACOT7）**。
- **新的 v3 代表集**：按 v3 F1 权重 rank 取 top5 = `HABP2, SLC34A2, SPATS2L, SLC10A3, DAB2`；top8 = 上述 5 个 + `MON1A, USP44, ZP3`。Table S1_v3 仍保留全部 43 个有数据的 F1 基因，以保证统计完整；top5/top8 作为稿件代表基因建议。

## 4. 输出文件清单（全部为 _v3，未覆盖任何 v2 产物）

1. `manuscript/submission/tables_v3/Table_S1_cpg_stats_v3.csv` — 43 行 v3 F1 基因 promoter CpG 统计（含 ≥1x/5x/10x 与保留率）
2. `manuscript/submission/tables_v3/Table_S8_cpg_depth_summary_v3.csv` — v3 口径 CpG depth & sensitivity summary
3. `data/processed/m4_mofa/Table_S1_cpg_stats_v3.csv` — 副本
4. `data/processed/m4_mofa/Table_S8_cpg_depth_summary_v3.csv` — 副本
5. `data/processed/m4_mofa/cpg_matched_analysis_v3/cpg_matched_sensitivity_v3.csv` — v3 matched 指标
6. `data/processed/m4_mofa/cpg_matched_analysis_v3/matched_null_medians_v3.npy` — 10,000 次 matched null 分布
7. `data/processed/m4_mofa/cpg_v3_metrics.json` — 全部关键数字（v2 校验 + v3 + 深度 + 锚基因 + 文件清单）
8. `scripts/cpg_v3_recompute.py` — 重算脚本（含 v2 校验逻辑，可复跑）
9. `data/processed/m4_mofa/v3_F1_cpg_summary_2026-12-03.md` — 本文件

## 5. 失败/限制如实记录

- 原始 CGmap 文件与 `data/raw/pig_genes.gtf.gz` 均已删除；本次未重新下载，全部复用存盘 per-gene 统计，GTF 用 Ensembl 113 替代（理由见第 0 节）。因此无法在本次重算中重新计算 CGmap 层面的每样本 CpG 数，`n_cpg_1x/5x/10x` 沿用存盘的 3-CGmap 汇总值。
- v2 的 matched permutation P 与背景 density 未逐位复现（见第 1 节），已标注偏差，未猜测数字。
- APP 无 CpG 统计行，v3 分析实际 n=43/44，未做插补。
