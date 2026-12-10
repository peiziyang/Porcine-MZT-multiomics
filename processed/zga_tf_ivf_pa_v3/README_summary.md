# 方案 B：经典 ZGA TF 在 IVF vs PA 各期的差异表达（GSE164812）

**日期**：2026-12-03　**数据**：GSE164812（Du 2021），42 胚胎全量，无采样子集
**脚本**：`_revision_20261202/scripts/zga_tf_ivf_pa_v3.py`
**结果文件**：`zga_tf_ivf_pa_all_tests_v3.csv`（100 检验全表）、`zga_tf_ivf_pa_summary_v3.json`

## 1. 数据与口径

- 样本构成：IVF 1C/2C/4C/8C = 3/6/9/3；PA 1C/2C/4C/8C = 3/6/9/3（共 42，SRR13435640–13435681）。
- 两个互补注释矩阵（**同一批样本**，双注释交叉验证）：
  1. **Ensembl 113**（stranded 定量，`_ready_expr.tsv` log 尺度）：17 个经典基因（KLF4/KLF17/TBX3/TEAD4/YAP1/WWTR1/TFAP2C/TDG/SNAI1/RSRP1/ELF5/CDX2/NANOG/SOX2/LIN28A/LIN28B/NOBOX）。
  2. **T2T ACSBR0**（raw counts → log2(CPM+1)，`ZGA_gene_matrix.tsv`）：8 基因（DUXA_like/DUXB/DUX4_like/ZSCAN4/POU5F1/TBX3/KLF4/LIN28A），补 Ensembl 113 缺失的 DUX 家族/ZSCAN4/POU5F1。
- 统计：每基因 × 每期 IVF vs PA 双侧 Mann-Whitney U（n=3v3 / 6v6 / 9v9），BH-FDR 在全部 100 个 gene×stage 检验内校正。

## 2. 结果（如实，全部落盘可复现）

### 主结论：FDR<0.05 = **0/100**；名义 p<0.05 = 9/100

**无一经典 ZGA TF 在任何期通过多重校正。**

### Top 名义信号（均 FDR NS，引用时必须标注 FDR）

| source | gene | stage | mean IVF | mean PA | diff (IVF−PA) | p | FDR |
|---|---|---|---|---|---|---|---|
| Ens113 | YAP1 | 2C | 9.26 | 12.11 | −2.85 | 0.0065 | 0.441 |
| T2T | POU5F1 | 4C | 2.94 | 10.42 | −7.48 | 0.0073 | 0.233 |
| Ens113 | KLF17 | 2C | 0.00 | 0.52 | −0.52 | 0.022 | 0.500 |
| Ens113 | TBX3 | 8C | 5.73 | 0.20 | +5.52 | 0.0495 | 0.500 |
| Ens113 | TFAP2C | 8C | 4.70 | 0.85 | +3.85 | 0.0495 | 0.500 |
| Ens113 | NANOG | 8C | 1.66 | 0.05 | +1.62 | 0.0495 | 0.500 |
| T2T | DUXA_like | 8C | 14.33 | 15.53 | −1.20 | 0.0495 | 0.454 |
| T2T | TBX3(T2T) | 8C | 9.00 | 15.42 | −6.42 | 0.0495 | 0.454 |

### 4C 期（重点期）方向模式

- 2C/4C：多数 ZGA TF 在 PA 均值**更高**（KLF4 −0.98、KLF17 −1.30、TBX3 −2.89、TFAP2C −1.26、NANOG −2.25、TDG −0.69、SNAI1 −0.81、ZSCAN4 −1.42、DUXA_like −0.48），均 NS。
- 8C：模式反转，IVF 显著走高的趋势（TBX3/TFAP2C/NANOG +3.9~+5.5），反映 IVF 正常发育 vs PA 8C 少数存续胚胎的落差（均 NS）。
- DUXB 2C/4C 方向相反（IVF>PA，+3.06~+3.73，NS）。

## 3. 解读（写入稿件的红线）

1. **如实呈现**：单基因水平上经典 ZGA TF 的 IVF vs PA 差异在所有期均未达 FDR 显著。不得挑选名义 p<0.05 的基因当作"显著差异"引用。
2. **叙事定位**：该阴性结果**支持 v3 降级后叙事**——PA 发育阻滞不是单一 ZGA TF 表达缺失可解释的，而是 F4"合子激活结构程序"层面的多基因协调缺失（程序级 phenotype），与 v3 F4 的结构零、pseudobulk NB-GLM 结果（PA −3.52, p=2e-4）一致。
3. **与 3-layer 因果框架呼应**：L1 单 TF 代理推断在本数据功率不足（100 检验 0 显著；DNMT1 虚拟 KO 已作废），因果证据须依赖 L3 文献扰动（DUXA KO、PDHA1 KO、TBX3 KD、lncFKBPL 干扰，见 PMID 验证文档）。
4. **限制**：每期 n=3~9，MWU 功率有限；FDR 在 100 检验内校正偏保守；Ensembl 113 缺 DUXA/OBOX/LEUTX（已知注释限制，由 T2T 补齐）；POU5F1 4C 名义 p=0.0073（PA 高 ~7.5 log2 单位）值得后续关注但不得作为结论。

## 4. 复现

```bash
python _revision_20261202/scripts/zga_tf_ivf_pa_v3.py
# 输入：E:\Workbuddy\小布ZA 分析\research\pig_zga_causal\data\GSE164812\_ready_expr.tsv + _ready_meta.tsv
#      E:\Workbuddy\2026-08-24-13-07-47\t2t_results\ZGA_gene_matrix.tsv
```
