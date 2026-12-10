# v3 F4 胚胎级结构零统计（2026-12-03，供 REV9 叙事）

来源：nbglm_embryo_level_PAvsIVF_stageAdj_v3.csv + pseudobulk_counts_per_embryo_nbglm_v3.csv + Table_S4_gene_set_membership_v3.csv

- F4 胚胎级映射基因：32/44（NB-GLM 过滤后）
- 结构零（10 个 PA 胚胎全零、≥1 个 IVF 胚胎表达）：**12 个**
  ID2, COL4A2, CLU, ACTA2, MAGED1, TSPAN6, CORO1B, RCN1, ITM2C, SPARC, ANXA6, FKBP10
  （全部为 ECM/细胞粘附/膜相关——与 v2 F3 的 11 个结构零生物学一致）
- 全集合：mean = −13.24，median = −6.30，IQR = (−29.61, −2.15)
- 可检测子集（n=20，排除结构零）：mean = −3.02，median = −2.71
- 对照 v2 F3（稿件原文）：11 个结构零、mean −13.80、median −6.99、可检测子集（n=17）mean −2.79

cell 级（stage-adjusted DESeq2）：36 mapped，padj<0.05 = 15，正 LFC = 7/36（19.4%）

结论：v2 F3 → v3 F4 的叙事迁移结构完整；稿件中"bounded fold changes / structural zeros / median 与可检测子集更可解释"的整段方法论讨论可平移到 F4 口径。
