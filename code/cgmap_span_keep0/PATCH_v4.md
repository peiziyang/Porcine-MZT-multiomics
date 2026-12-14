# PATCH v4 — 两个 bug 已定位，改完应该 PASS

生成：2026-12-12 07:50 | 针对 `MZT_CGmap_span_recompute_20261211.zip` + v1 运行结果

## 一句话

`NOT EXACT` 不是数据问题，也不是口径（加权/未加权）问题。是**两个确定性 bug**：
区间整体偏了 1 bp，加上中位数填补的轴用错了。两处都改完，`max|d|` 应该落到 1e-6 以下。

## Bug 1（主因）：基因区间整体右移 1 bp

发表版走的是 bedtools 这条路：

```bash
# 基因 BED（0-based）
awk '{print $1"\t"$4-1"\t"$5}'   →  [start-1, end)
# CpG 位点 BED（把 1-based 的 CGmap pos 直接当 0-based 用）
awk '$4=="CG"{print $1"\t"$3"\t"$3+1}'   →  [P, P+1)
```

两个 BED 求重叠（至少 1 bp），化简后是：

```
start-1 < P+1  且  P < end      ⇒      start-1 ≤ P ≤ end-1        （P = CGmap 1-based 位置）
```

**而 v1 的 `data/genespan.bed.gz` 直接用了 GTF 的 1-based `$4` / `$5`**，于是判据变成
`start ≤ P ≤ end` —— 整体右移 1 bp，上边界多收 1 个位点、下边界漏 1 个位点。

这也顺带解释了另外两个脚本为什么天生对不上：`cgmap_to_gene_v2.py` 和
`cgmap_to_gene_methylation.py` 里写的是 `pos >= start-1 & pos < end`，即 `[start, end]`，
和 bedtools 差 1 bp。

### v1 结果的全部特征，都由这 1 bp 解释

用拿回来的 `AF4_65` span 表本地逐基因比对（32,910 个可对基因）：

| 检查 | 结果 | 含义 |
|---|---|---|
| `n_A=1` 且 `0<mean_A<1` | **94.87 %** 精确 | 平均口径确实是未加权，无加权问题 |
| `n_A=1` 且 `mean_A==1` | **99.60 %** 精确 | 同上 |
| `n_A=1` 且 `mean_A==0` | **0.00 %** 精确 | 零值丢弃+填补，预期内 |
| 排除 `mean_A==0` 后整体 | **92.70 %**（原 47.8 %） | 剩下的就是边界问题 |
| `\|d\|×n_A` 分位（5/25/50/75/95） | −1.92 / −0.38 / 0.07 / 0.47 / 1.02 | **集中在 0~1 ＝ 单一位点签名** |
| 精确率 vs 位点数 | n=1 99.3 % → n>100 88.1 % | 位点越多，边界被踩中的组合越多 |

典型放大案例 `NLRP2B`（`ENSSSCG00000053371`，全长 138 bp）：v1 算 `n=1, mean=1.0`，
发表版是 `0.42`。因为唯一的 CpG 落在 `end` 上 —— bedtools 那边算成 `-null 0`，
被 awk 的 `$5>0` 丢掉，变成 NaN，再填成该基因的跨样本中位数。
**边界位点归属错 + 零值丢弃 = 0.5 量级的跳变**，大偏差就是这么来的。

## Bug 2：中位数填补的轴用错了

`step4_assemble_validate.py` 里 `drop` 是 **genes × samples**，而

```python
drop = drop.fillna(drop.median(axis=0))    # ← v1：这是"每个样本"的中位数
```

发表规则是**该基因跨样本的中位数**，应该沿 axis=1：

```python
med = drop.median(axis=1)
drop = drop.T.fillna(med).T                # ← v2
```

原来 m12 里之所以对，是因为那一步的 frame 是 samples × genes，默认 `axis=0` 正好是基因方向。
转置之后轴就反了。**你们 v1 报告里"实测 axis=0 用样本中位数、与 README 不符"的判断是对的**，
不是 README 写错，是代码在转置后没跟着改轴。

## 改法（三步，不用重下 CGmap）

在原来那个目录（`~/mzt_cgmap_span`）里：

```bash
# 1. 覆盖三个文件
cp PATCH_v4/data/genespan.bed.gz            data/genespan.bed.gz
cp PATCH_v4/step3_aggregate.py              step3_aggregate.py
cp PATCH_v4/step4_assemble_validate.py      step4_assemble_validate.py

# 2. 旧的 span 表是错的区间，必须清掉（保留 cgmap_tmp！）
rm -rf out/span

# 3. 先只跑 1 个样本验证，通过了再全量
python step3_aggregate.py --cell AF4_65
python step4_assemble_validate.py
```

看 `out/validate_report.txt`：

- **`VERDICT: PASS` 且 `max|d| < 1e-6`** → 机制确认，跑全量
- 还是 NOT EXACT → 把报告发回来，**不要**自己调参数

全量：

```bash
python step3_aggregate.py --all --workers 3
python step4_assemble_validate.py
```

**先确认一件事**：`cgmap_tmp/` 里那 33 个 `.CGmap.gz` 还在吗？
- 还在 → 上面全程纯计算，10~20 分钟
- 已被清掉 → 要重下，`python step2_download.py` 约 26 分钟（`--resolve ftp.ncbi.nlm.nih.gov:443:130.14.250.10`，8–12 连接）

## 这版加的防呆

`step4` 起来第一件事会校验 `genespan.bed.gz` 的版本：查 `ALDH1A1`
（`ENSSSCG00000028996`）的 start 是 `226161298`（v2）还是 `226161299`（v1）。
拿错文件直接 `FATAL` 退出，不会再白跑一轮。

`step3` 的 `resolve_chrom` 补了 scaffold 版本后缀双向匹配：GTF 里是
`AEMK02000127.1`，CGmap 里可能不带 `.1`。之前会静默丢掉 311 个 unplaced contig。

## 跑完之后要什么

**不要回传 tgz**（资料库的 drive 类型我这边取不到，报 56181）。只要两样：

1. `out/validate_report.txt` → 作为**文档**上传
2. keep0 矩阵里 **2,552 基因 × 32 样本**的子矩阵（即 `meth_view_for_mofa.csv` 对应的基因和细胞）
   → 作为**表格**上传（约 1 MB；单表 10,000 行上限对它是够的）

全矩阵（35,011 × 33）留在服务器上就行，我只需要校验结论加那一小块。
