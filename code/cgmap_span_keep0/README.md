# 任务：从 GEO 原始 CGmap 精确重算基因跨度甲基化矩阵

> 给执行本任务的机器（学校那台 WorkBuddy）：这是一个**自包含**的命令行任务包。
> 不需要访问任何别的项目目录，不需要联网到实验室服务器，只需要能连 NCBI。
> 预计占用 **约 40 GB 下行流量、4 GB 磁盘、1–3 小时**。

---

## 0. 一句话背景（为什么值得跑）

有一篇猪 MZT 多组学论文（32 个 GV 卵母细胞 × 2,552 基因，RNA + DNA 甲基化双视图，
MOFA+ 拟合），外审指出甲基化视图的构建方式有两处问题：

1. **区间**：正文写的是 TSS ± 2 kb 启动子，实际用的是 GTF 基因跨度（gene start–end）；
2. **零值**：老流程把「甲基化水平恰为 0」的基因当缺失值，用该基因跨样本中位数填补 ——
   相当于把「真的没甲基化」误当成「没测到」，系统性抬高数值。

第 2 条已经在另一份独立矩阵（gene body 版本）上量化过，但**区间和零值两个因素同时变了**，
无法归因。要闭合这个问题，必须回到**原始 CGmap**，按「gene span + 保留真 0」重建一次矩阵。
原始 44 个 `.CGmap.gz` 本机已全部丢失、两台实验室服务器上也没有，
只剩 GEO 上的 `GSE235729_RAW.tar`（64 GB）。**这就是本任务。**

跑完产出的 `out/methylation_span_keep0.csv` 是决定论文里
Fig. 1F / Fig. 2 / Table S6 / Table 2 的 F1 行是否需要改的唯一依据。

---

## 1. 环境

| 项目 | 要求 |
|---|---|
| Python | 3.9 及以上（3.13 已测） |
| 依赖 | `numpy pandas scipy h5py`，以及 **`mofapy2`**（第 5、6 步必需） |
| 磁盘 | ≥ 10 GB 可用（峰值约 4 GB，跑完自动删） |
| 网络 | 能访问 `ftp.ncbi.nlm.nih.gov`，支持 HTTP Range 请求 |

安装依赖（国内用清华镜像快很多）：

```bash
pip install numpy pandas scipy h5py mofapy2 tabulate -i https://pypi.tuna.tsinghua.edu.cn/simple
```

`tabulate` 只是为了让报告表格好看，缺了会自动降级，不影响结果。

---

## 2. 怎么跑

在本文件所在目录下：

```bash
python step1_tar_index.py --help 2>/dev/null || true   # 各步都可用 --help 查看参数
python run_all.py --workers 3
```

`run_all.py` 会依次做：读 tar 成员索引 → 逐样本「下载一节 → 聚合到基因 → 立刻删除」→
合并 + 校验 → MOFA 重拟合 → 基因集置换 → 生成报告。
`--workers 3` 表示同时处理 3 个样本，**峰值磁盘约 4 GB**；网络快可以开到 6。

跑完看 `out/REPORT.md`。

### 也可以分步跑（便于中断续跑）

```bash
python step1_tar_index.py                 # 读出 64 GB tar 里每个成员的字节偏移（几十个小请求）
python step2_download.py --workers 3      # 只下载（--keep 保留文件，默认下完不删）
python step3_aggregate.py --all --workers 3
python step4_assemble_validate.py         # 关键：复现校验
python step5_mofa_span.py
python step6_perm_span.py
python step7_report.py
```

断点续跑是安全的：

* `out/tar_index.csv` 存在就跳过第 1 步（删掉它可重建）；
* 已下完的文件按字节数校验；未下完的 `.part` 从断点继续，不重头来；
* `out/span/<细胞>.csv` 已存在的样本，第 3 步会自动跳过。

单个样本先试水（**强烈建议**，确认网络和解析都对再放全量）：

```bash
python step1_tar_index.py                       # 建索引，必须先做
python step2_download.py --only AF2_83 --keep   # 只下一个样本，留着文件
python step3_aggregate.py --cell AF2_83         # 看日志里 CG 数和 mapped 数是否合理
```

`AF2_83` 对应 `GSM7508604_AF2_83.CGmap.gz`，是本任务 33 个样本里最深的一个（约 44M 个 CG 位点），
拿它试水最能暴露问题（也最耗时，约 5–10 分钟聚合）。

---

## 3. 验收标准（请逐条确认后再回传）

| # | 检查 | 通过的样子 |
|---|---|---|
| 1 | `out/validate_report.txt` 第一行 | `VERDICT: PASS` |
| 2 | 同一文件的 `max_abs_diff_positive` | 小于 `1e-6`（预期 `1e-10` 量级） |
| 3 | `out/convention.json` | `"convention": "A"` |
| 4 | `out/span/` 里有 **33** 个 csv | 33 个样本全部完成 |
| 5 | `out/methylation_span_keep0.csv` | 约 3.5 万行 × 33 列，含真 0 |
| 6 | `out/geneset_test_span.csv` | 有 F1_span / F4_span 等行，`n_perm = 10000` |

第 1–3 条是**证明这个重实现是对的**：把「丢掉零值」这条旧规则作用回新矩阵，
必须能逐值复现已发表的 `methylation_matrix.csv`（48 个以上真实条目、误差 1e-10 级）。
只要这条通过，`keep0` 矩阵与发表版本的差异就**只可能**来自零值处理。

如果第 1 条不是 PASS：**停下来，不要继续**，把 `out/validate_report.txt` 和
`out/validate_vs_published.csv` 回传，由这边判断。

---

## 4. 要回传什么

把整个 `out/` 目录压缩后回传（预计 5–20 MB），关键是：

```
out/REPORT.md                     ← 先看这个
out/validate_report.txt           ← 复现校验
out/methylation_span_keep0.csv    ← 交付物本体
out/mofa_span/comparison.csv      ← F1 权重与发表版/body 版的一致性
out/mofa_span/core_gene_ranks.csv ← DNMT1/ZP3/ZP4/GDF9/RARRES1 排名变化
out/mofa_span/top44_span.csv
out/geneset_test_span.csv         ← 置换 P
```

**不需要回传** 40 GB 的 CGmap，也不要回传 `cgmap_tmp/`。

---

## 5. 别做的事

* 不要改 `data/` 里的任何文件 —— 它们是参考输入（发表版本矩阵、RNA 视图、ID 映射、
  基因区间表），改了校验就失去意义。
* 不要改 `step5_mofa_span.py` 里的 MOFA 超参数（7 因子 / spike-and-slab / seed 42 /
  `convergence_mode="medium"`）。发表版本的拟合就是这一组，改了就无法对比。
* 不要为了提高速度降低 `N_PERM`（默认 10,000）。置换 P 值的精度依赖它。
* 不要用 7 列版 CGmap。本包按 **8 列**解析
  （`chr, nucleotide, position, context, dinucleotide, methylation_level, mC_reads, total_reads`），
  GEO 上的就是 8 列。如果日志里 `CG=0`，说明列数不对，立刻停。

---

## 6. 常见问题

**下载很慢或中断**
NCBI 对单连接有限速，多开 `--workers` 更有效；中断后直接重跑同一命令，会从 `.part` 续传。

**NCBI 返回 403 / 429**
加长重试间隔即可（`step2_download.py` 内置 6 次指数退避）。持续失败可先跑
`python step2_download.py --check` 看已下载多少，再决定是否换时段。

**`mofapy2` 装不上**
先确认 Python ≥ 3.9；若 pip 解析冲突，用干净环境：
`conda create -n mzt python=3.11 -y && conda activate mzt && pip install ...`
第 5、6 步跑不了时，前 4 步的结果仍然有价值（矩阵+校验），可以先回传。

**磁盘不够**
把 `--workers` 降到 1（峰值约 1.5 GB），或先 `--keep` 全下完再聚合（那样需要 40 GB）。

**第 5 步报 `top44` / 因子列缺失**
说明 MOFA 没跑出 7 个因子（数据异常时会发生）。回传 `out/mofa_span/selfcheck.json`
和日志即可，不要手工改因子数。

---

## 7. 包内文件

```
config.py                 路径、GEO 地址、MOFA 超参数（集中在这里）
run_all.py                一键驱动（推荐入口）
step1_tar_index.py        64 GB tar 的成员索引（HTTP Range 读 tar 头）
step2_download.py         按字节区间下载单个 .CGmap.gz，可续传
step3_aggregate.py        CGmap → 基因跨度（同时算 A/B 两种区间规则）
step4_assemble_validate.py 合并矩阵 + 与发表版逐值比对（关键校验）
step5_mofa_span.py        用新 METH 视图重拟合 MOFA+，与 3 个参照对比
step6_perm_span.py        基因集表达匹配置换（10,000 次）
step7_report.py           汇总成 out/REPORT.md 并按预设规则给结论
data/                     35,682 个基因区间(v113 GTF)、33 样本清单、
                          RNA/METH 视图、ID 映射、发表版矩阵、DESeq2 表、参考权重
```
