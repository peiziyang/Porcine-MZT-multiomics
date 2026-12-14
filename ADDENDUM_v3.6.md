# ADDENDUM v3.6 — 2026-12-12

Base: v3.5 (310 entries, built 2026-12-11 09:42). v3.6 = v3.5 + the files listed below,
nothing removed, nothing overwritten except `README.md`, `CITATION.cff` and
`processed/m4_mofa/Table_S14_sensitivity_v3.csv`.

## 1. Why this release exists

v3.5 cannot reproduce Supplementary Table S14. The sensitivity analysis behind that table was
added to the manuscript on 2026-12-11 at 22:03, i.e. **after** v3.5 was built, and the later
gene-span refit followed on 2026-12-12. Publishing v3.5 would deposit a package in which a
supplementary table has no supporting script or source file.

A second, narrower problem was found during this audit: the stored table
`processed/m4_mofa/Table_S14_sensitivity_v3.csv` still carried the **gene-body** values in its
"true zeros kept" column, while the submitted Supplementary Table S14 carries the **gene-span**
values. Twelve of fourteen rows disagreed. The manuscript table was correct; the stored table
and its generator were stale. Both were corrected here.

## 2. New code

| Path | Role |
|---|---|
| `code/sens_cpm_mofa.py` | refit with ln(CPM+1) replacing ln(count+1); source of the ln(CPM+1) column of S14 |
| `code/sens_meth_fixed_mofa.py` | gene-body refit, audit only (interval **and** zero rule changed) |
| `code/sens_zero_handling_mofa.py` | gene-body variant driver |
| `code/sens_geneset_perm.py` | gene-set permutation on the sensitivity variants (10,000 permutations, seed 42) |
| `code/sens_loeo_bootstrap.py` | leave-one-stage-out and bootstrap confidence intervals, B = 2,000, resampling unit = embryo |
| `code/make_table_s14.py` | builds `Table_S14_sensitivity_v3.csv`; **revised in v3.6** to take the two true-zero columns from the gene-span refit |
| `code/verify_s14_vs_docx.py` | rebuilds the 14 × 2 value strings of Supplementary Table S14 from the stored CSV and compares them with the submitted docx |
| `code/cgmap_span_keep0/step1_tar_index.py` | index a remote tar by reading 512-byte headers via HTTP Range |
| `code/cgmap_span_keep0/step2_download.py` | resumable member download (`.part` files) |
| `code/cgmap_span_keep0/step3_aggregate.py` | per-gene methylation over the gene span; unweighted mean of CG ratios, `sA += ratio; nA += 1` |
| `code/cgmap_span_keep0/step4_assemble_validate.py` | assemble the 2,552 × 32 matrix and validate against the published one |
| `code/cgmap_span_keep0/step5b_mofa_keep0span.py` | MOFA+ refit on the gene-span keep-zero matrix, hyper-parameters identical to `m13b_mofa_v3_fixed.py` |
| `code/cgmap_span_keep0/step6_attribution.py` | the single-variable attribution experiment (H_zero vs H_resid) |
| `code/cgmap_span_keep0/step7_perm_span_keep0.py` | gene-set permutation on the gene-span top-44 sets |
| `code/cgmap_span_keep0/genespan.bed.gz` | gene-span intervals, `start-1 … end-1` — see §5 |
| `code/cgmap_span_keep0/genespan_v1_offbyone_SUPERSEDED.bed.gz` | the earlier, off-by-one interval file, kept so the error in §5 is auditable |
| `code/cgmap_span_keep0/PATCH_v4.md`, `README.md`, `config.py`, `run_all.py`, `requirements.txt` | how to run the chain and what the patch fixed |

## 3. New processed data

| Path | Role |
|---|---|
| `processed/m4_mofa/sensitivity_cpm/` | ln(CPM+1) refit: comparison table, factors, r2, RNA and METH weights, model |
| `processed/m4_mofa/sensitivity_meth_fixed/` | gene-body refit: same set; audit only |
| `processed/m4_mofa/Table_S14_sensitivity_v3.csv` | **revised**: gene-span values in the true-zero columns, gene-body values moved to `*_body_audit` columns |
| `processed/m4_mofa/geneset_test/gene_set_permutation_sensitivity.csv` | permutation results for the sensitivity variants |
| `processed/m4_mofa/cgmap_span_keep0/keep0_submatrix_2552x32.csv` | the gene-span keep-zero methylation matrix (first column `gene_name`) |
| `processed/m4_mofa/cgmap_span_keep0/r2_per_view_keep0span.csv` | per-factor, per-view variance shares of the gene-span refit — **the source of S14's true-zero column** |
| `processed/m4_mofa/cgmap_span_keep0/factors_keep0span.csv`, `factors_H_zero.csv`, `factors_H_resid.csv` | factor scores of the three refits |
| `processed/m4_mofa/cgmap_span_keep0/weights_METH_keep0span.csv`, `weights_RNA_keep0span.csv`, `weights_METH_H_zero.csv`, `weights_METH_H_resid.csv` | weight profiles |
| `processed/m4_mofa/cgmap_span_keep0/perm_span_keep0.csv` | permutation, gene-span sets vs published sets |
| `processed/m4_mofa/cgmap_span_keep0/attribution.json`, `selfcheck.json` | attribution summary; run self-check (32 cells, 2,552 genes, alignment errors 0) |
| `processed/m4_mofa/cgmap_span_keep0/REPORT_span_keep0.md`, `validate_report_v4.md` | full result narrative and the matrix validation report |
| `processed/m4_mofa/cgmap_span_keep0/genespan.bed.gz` (+ `_SUPERSEDED` copy) | interval files, duplicated here so the matrix can be rebuilt from this directory alone |

## 4. What did not change

- No factor was reordered; factor-score concordance with the published fit is |r| ≥ 0.984 for
  all seven factors (F1 +0.998, F2 +1.000, F4 +1.000, F6 +0.998).
- The RNA view is essentially untouched: per-factor Δ in variance share ≤ 0.04 pp.
- F4 remains the robust gene set in the independent PA/IVF cohort: permutation P = 0.0002 under
  the published matrix and under the gene-span keep-zero matrix, BH 0.0007 in both.
- F1 and F6 remain non-significant on both variants (F1 0.213 → 0.317; F6 0.946 → 0.535).
- Every v3.5 entry is present byte-identically. The only overwritten files are `README.md`,
  `CITATION.cff` and `Table_S14_sensitivity_v3.csv`.

## 5. The 1-bp interval error, recorded

The first version of `genespan.bed.gz` was generated directly from the GTF `$4/$5` columns
without the BED half-open adjustment, which shifted every interval one base to the right. Against
the published matrix this gave 81.41% exact reproduction, mean |d| 0.0257, r 0.9197. With the
correct `start-1 … end-1` intervals the figures are 93.00%, mean |d| 0.0037, r 0.9953. The
remaining 5% of entries are boundary residuals (max |d| = 0.98 on a 0–1 scale) and are shown by
the attribution experiment in §6 to be irrelevant to inference. The off-by-one file is shipped
under a `_SUPERSEDED` name rather than deleted so this claim can be checked directly.

## 6. The attribution result, in one paragraph

Restoring only the 385 entries whose published value was exactly zero — with everything else
held at the published matrix — reproduces the entire F1 top-44 turnover (14 of 44 genes shared
with the published set; methylation weight profile r = 0.761). Overwriting instead the 3,724
entries that differ only at interval boundaries leaves the set almost intact (41 of 44;
r = 0.996). Therefore the instability of which genes occupy the F1 top 44 is a consequence of the
published zero-handling rule, not of interval assignment and not of a coding error. This is the
one-sentence justification for the manuscript's statement that membership of the five-gene set,
unlike the factor itself, is not invariant to that rule.

## 7. How to check this release

```bash
python code/verify_s14_vs_docx.py       # needs the submitted Supplementary docx; prints 14/14, 28/28
python code/cgmap_span_keep0/step6_attribution.py   # needs the three weight profiles, shipped
```

A reader without the submitted docx can still check the numbers against
`processed/m4_mofa/Table_S14_sensitivity_v3.csv` and
`processed/m4_mofa/cgmap_span_keep0/r2_per_view_keep0span.csv`, which are the authoritative
sources for every value printed in Supplementary Table S14.

## 8. Running these scripts outside the author's machine

Every script added in v3.6 carries an absolute `BASE` (or `MF`) constant pointing at the
author's working directory, e.g. `E:/Workbuddy/2026-07-27-11-58-27/data/processed`. After
extracting the archive, set that one line to the extraction path:

```bash
cd Porcine-MZT-multiomics
sed -i 's#^BASE = .*#BASE = "'"$PWD"'/processed"#' code/make_table_s14.py
```

Which scripts need what:

| Script | External input needed |
|---|---|
| `code/make_table_s14.py` | nothing beyond the archive (all inputs shipped) |
| `code/cgmap_span_keep0/step6_attribution.py` | nothing beyond the archive |
| `code/cgmap_span_keep0/step7_perm_span_keep0.py` | the DESeq2 table, shipped as `processed/deseq2/m15_deseq2_overall_IVFvsPA_stageAdj.csv` |
| `code/verify_s14_vs_docx.py` | the submitted Supplementary docx (path passed at the top of the file) |
| `code/sens_*.py` | `m7_raw_counts.csv.gz` and the MOFA inputs, both shipped under `processed/` |
| `code/cgmap_span_keep0/step1–step4` | the GEO archive `GSE235729_RAW.tar` (64 GB, not shipped) and the GTF used for the intervals |

The first three can therefore be run immediately after editing one line, which is the reason
they are named in §7: they are the checks that verify the numbers this release exists to fix.
