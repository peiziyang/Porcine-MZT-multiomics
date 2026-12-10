# Waddington-OT 不含 GSE164812 敏感性分析

## 方法与执行范围

- **Layer A（精确重算）**：仅使用 `m2_harmony_corrected.csv` 与 `m2_metadata.csv` 的 1910 个 atlas 细胞；in_vivo E0–E8 拟合 StandardScaler，E8 KMeans（k=3, seed=42, n_init=10），相邻 stage 使用 Sinkhorn OT（ε=0.05×median squared distance, numItermax=1000, stopThr=1e-5），并计算 fate entropy。Old 值来自原始 1955 细胞输出的 `m5_ot_vivo_fate.csv`；old E8 KMeans 簇大小由原始 embedding 在内存中重算，因原文件未保存簇标签。
- **细胞集合 caveat**：old 文件有 1914 个 in_vivo 细胞，new atlas 有 1910 个；old E0–E8 为 635 个，new 为 632 个。两文件相差 45 个细胞，而非仅 41 个 GSE164812 IVF/PA 细胞；new E5/E6 各少 2/1 个 in_vivo 细胞。因此 Layer A 是“可用 no-GSE atlas”敏感性重算，不是严格仅删除 41 个 GSE 细胞的配对重算。
- **Layer B（近似投影）**：要求 m7 表达矩阵与 GSE164812 FPKM 的 `GeneName` 精确 symbol 匹配率至少 80%。匹配率为 **69.8677%**（8767/12548），低于阈值，故按预注册规则**停止，不进行 PCA 或 displacement 重算**。因此没有 new-space displacement 或 Mann–Whitney 结果；原空格结果仅作为基准列出。
- 所有数字由本次脚本实际运行产生；未修改或覆盖任何既有结果文件。
- **执行环境**：默认 Python 3.13.12 的 `import ot` 被 Windows 应用程序控制策略阻止（`partial_cython.dll`）；改用已存在且可正常导入 POT 的 bundled Python：`C:\Users\peiya\.workbuddy\binaries\python\envs\default\Scripts\python.exe`（POT 0.9.7.post1, scikit-learn 1.9.0）。未创建或修改 conda 环境。

## Layer A：fate entropy

| Stage | Old mean±SD (n) | New mean±SD (n) | Δ mean (new−old) |
|---|---:|---:|---:|
| E0 | 0.991042±0.005144 (4) | 1.027126±0.013322 (4) | +0.036084 |
| E1 | 0.990871±0.005977 (6) | 1.019765±0.015075 (6) | +0.028894 |
| E2 | 0.990602±0.008289 (16) | 0.987794±0.072875 (16) | -0.002808 |
| E3 | 0.988550±0.017544 (96) | 0.944795±0.123187 (96) | -0.043755 |
| E4 | 0.979230±0.045875 (30) | 0.891445±0.167634 (30) | -0.087785 |
| E5 | 0.955082±0.081546 (91) | 0.838429±0.261466 (89) | -0.116652 |
| E6 | 0.876812±0.153770 (105) | 0.709366±0.350224 (104) | -0.167446 |
| E7 | 0.598891±0.272362 (120) | 0.221042±0.320786 (120) | -0.377848 |
| E8 | -0.000000±0.000000 (167) | -0.000000±0.000000 (167) | +0.000000 |

- Spearman ρ（stage vs stage-mean entropy）：old = **-1.000000**（p=0）；new = **-1.000000**（p=0）。
- E8 KMeans 三簇细胞数（按大小排序；簇 ID 本身不可比）：old = **22, 71, 74**；new = **33, 56, 78**。

**✅ Layer A 结论**：entropy 随 stage 下降的方向保持。因此，就 fate entropy 的方向性结论而言，移除 GSE164812 后原结论稳健；精确数值变化见上表。

## Layer B：displacement 基准与失败项

| Condition | Stage | Old mean±SD (n) | New mean±SD (n) |
|---|---|---:|---:|
| in_vivo | E2 | 10.462147±1.915862 (16) | 未计算 |
| in_vivo | E3 | 10.330717±2.393274 (96) | 未计算 |
| in_vivo | E4 | 6.125447±1.520465 (30) | 未计算 |
| in_vivo | E5 | 6.581830±0.838293 (91) | 未计算 |
| in_vivo | pooled_E2-E5 | 8.334133±2.634649 (233) | 未计算 |
| IVF | E2 | 13.837100±1.148854 (3) | 未计算 |
| IVF | E3 | 9.160693±1.167898 (6) | 未计算 |
| IVF | E4 | 9.957794±1.488930 (9) | 未计算 |
| IVF | E5 | 9.629445±0.738054 (3) | 未计算 |
| IVF | pooled_E2-E5 | 10.237330±1.948412 (21) | 未计算 |
| PA | E2 | 13.284151±0.455586 (3) | 未计算 |
| PA | E3 | 10.257857±0.174206 (6) | 未计算 |
| PA | E4 | 9.405110±0.658779 (8) | 未计算 |
| PA | E5 | 8.808150±0.400812 (3) | 未计算 |
| PA | pooled_E2-E5 | 10.153246±1.509705 (20) | 未计算 |

| Stage | Old PA−IVF | New PA−IVF | Old MWU U | Old MWU p | New MWU |
|---|---:|---:|---:|---:|---:|
| E2 | -0.552949 | 未计算 | 5.000 | 1 | 未计算 |
| E3 | +1.097164 | 未计算 | 7.000 | 0.0926958 | 未计算 |
| E4 | -0.552684 | 未计算 | 43.000 | 0.531667 | 未计算 |
| E5 | -0.821295 | 未计算 | 7.000 | 0.382733 | 未计算 |
| pooled_E2-E5 | -0.084084 | 未计算 | 207.000 | 0.948011 | 未计算 |

**⚠️ Layer B 结论**：不可评估。精确基因匹配率 69.8677% < 80%，按任务规则未执行近似 PCA 投影。故不能声称 IVF/PA displacement 的相对差异在排除 GSE164812 后稳健，也不能报告 new-space Mann–Whitney U/p。Old-space 的 pooled PA−IVF 为 -0.084084，应结合逐 stage 差异解释，不宜将 pooled 近似零差值描述为强效应。

## 文件

- `sensitivity_results.csv`：所有 old/new 对比、诊断与统计数值。
- `layer_a_vivo_fate_no_gse164812.csv`：Layer A 新计算的逐细胞 fate entropy/max probability。
- 脚本：`E:/Workbuddy/2026-07-27-11-58-27/scripts/m5_wot_sensitivity_no_gse164812.py`
