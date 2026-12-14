# MZT\_CGmapSpan\_v4\_校验报告\_20261212

# MZT CGmapSpan v4 校验报告

**运行**：2026-12-12，老罗（10.130.37.13），`PATCH_v4`（genespan v2 + step3/step4）
**样本**：33/33 全量重跑（CGmap 复用，未重下）
**结论**：`VERDICT: NOT EXACT`，max|d| = 0.98

## 原始报告

```
CGmap -> gene span recompute: validation against the published matrix
==============================================================================
convention  shared_genes  shared_samples  n_both  n_published_positive  max_abs_diff_positive  mean_abs_diff_positive  frac_abs_diff_lt_1e6_positive  pearson_positive  published_pos_but_we_missing  we_positive_but_published_missing  n_true_zero_replaced_by_median
         A         34965              33 1153845               1153845                   0.98                0.003688                       0.929969          0.995263                             0                                  0                           36945
         B         34965              33 1153680               1153680                   0.98                0.003883                       0.887264          0.995038                           165                                  0                           36939

VERDICT: NOT EXACT. Best convention A still deviates by 9.80e-01.
         Do NOT use the keep0 matrix until this is explained; send this
         report back before any manuscript number is changed.

keep0 matrix: 35,010 genes x 33 samples
  exact zeros      : 37,122 (3.21 %)
  missing (no CpG) : 47,959 (4.15 %)
  mean level       : 0.5797   max 1.0000
  entries where the published rule swapped a true 0 for the gene
  median (i.e. how many values the old pipeline biased upward): 36,945
  of 1,153,845 comparable entries (3.20 %)
```
