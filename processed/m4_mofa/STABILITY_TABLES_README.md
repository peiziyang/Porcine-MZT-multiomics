# p1 稳定性表：三份文件的关系

本目录下与 F1 因子稳定性相关的文件有三个来源，**不要混用**。

## 1. `p1_factor_sensitivity.csv` / `p1_lo_donor_stability.csv`（无 `_v3` 后缀）

**MOFA+ 早期五因子模型的结果**，来自 `code/m24_p1_stability.py`。
Supplementary Table S5 的 (i)(ii) 两节即由此生成，稿件中已明确标注为
"under an earlier five-factor model and are included for reference"。

- `f1_top10` 为 **METH view** 的 F1 权重排序
- 五基因集（DNMT1, ZP3, ZP4, GDF9, RARRES1）恢复度：(i) 平均 4.0/5；(ii) 3/5/7/9 因子下均 5/5

## 2. `p1_factor_sensitivity_v3.csv` / `p1_lo_donor_stability_v3.csv`（`_v3` 后缀）

**当前七因子模型的结果**，2026-12-10 已修正。

修正前的版本只报告了 **RNA view** 的 F1 权重、
且无 view 标注。这属于指标误用：F1 的方差 57.83% 在 methylation view、仅 0.0022% 在 RNA view，
其 RNA 权重是 2e-4 量级的噪声，在噪声上做「F1 稳定性」会得到 0/5 的假阴性。

修正版并列报告两个 view，并新增三列：

| 列 | 含义 |
| --- | --- |
| `view` | `METH` 或 `RNA`，该行取自哪个 view 的 F1 权重 |
| `F1_model_column` | 因子对齐（匈牙利匹配到存档 v3 权重）后 F1 在该模型中的列号（1-based） |
| `F1_match_r` | 对齐相关强度；<0.9 表示该模型与参考结构偏离较大（如 3 因子 0.82、剔除 AF5 0.55） |

**METH view 的结果与稿件一致**：七因子模型 F1 top10 为
HABP2, SLC34A2, SPATS2L, SLC10A3, DAB2, MON1A, USP44, ZP3, PCID2, BPNT1，
五基因集中仅 ZP3 仍在其中——与正文所述 "only ZP3 of this set remains in the F1 top 44"
及 Supplementary Table S6 逐字一致。

> 口径提示：本表按 **top10** 计 recovery，正文 p22/p70 按 **top44** 计。
> 因此 9 因子模型此表显示 core5 = 0/5，原因是 ZP3 在该模型 F1 中排第 **12** 位
> （top10 之外、top44 之内）。两处不矛盾，引用时请注明口径。
> 另：5/7/9 因子下 DNMT1 排名 1239/1239/1338，ZP4、GDF9、RARRES1 均 >1600，
> 故该五基因集在七因子分解下确实不被沿用——与正文一致。

## 3. 为什么 v2 与 v3 的 F1 基因集完全不同

两者的因子结构不同（五因子 vs 七因子），F1 承载的方差成分也变了。
v2 的 F1 是卵母细胞母源基因模块（ZP3/ZP4/GDF9/DNMT1/RARRES1），
v3 的 F1 转为 HABP2/SLC34A2/SPATS2L 等。稿件已在 Results（p22）与 Discussion（p70）
如实说明该五基因集「不被沿用」，未作粉饰。

## 4. 复算

```bash
python code/m24b_p1_stability_dualview_v3.py
```

该脚本只读本目录下已存盘的模型权重 **`stability_all_factors_v3.npz`**（2.3 MB，含 3f/5f/7f/9f
与五次 leave-one-follicle-stage-out 的全部 `Wmeth` / `Wrna` / `Z`），**不需要重新训练 MOFA+**。
如需重训，见 `code/m24_p1_stability_v3.py`（但注意下一节的 view 顺序问题）。

## 5. 一个必须知道的坑

`mofapy2` 的 `W_list` **view 顺序在两次运行之间会翻转**。
`m24_p1_stability.py`(v2) 与 `m24_p1_stability_v3.py`(v3) 都写
`W_list[1]  # RNA view is index 1`，但 v2 那次实际拿到 METH、v3 那次拿到 RNA。
**永远不要用固定 index 判断 view**——请用 `Z @ W.T` 与标准化 view 数据求相关，
或直接用对齐后的权重矩阵（如本目录 `mofa_multiomics_weights_{METH,RNA}_v3.csv`）。

> 修订前的旧表未包含在本仓库，仅保留于作者侧的审计档案（`_audit_20261210/deprecated_RNAview_only/`），以免与本仓库的正确版本并列造成误读。
