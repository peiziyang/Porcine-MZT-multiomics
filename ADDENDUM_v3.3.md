# Addendum — v3.3

**Released:** 2026-12-10
**Supersedes:** v1.0 (10.5281/zenodo.22079173), v2.0 (10.5281/zenodo.22859097),
v3.0 (10.5281/zenodo.24830106), v3.1 (10.5281/zenodo.24930029), v3.2 (10.5281/zenodo.25029398)
**Concept DOI (always resolves to the latest version):** 10.5281/zenodo.22079172

## What changed relative to v3.2

This release **adds two analyses requested during peer review** and changes no
existing result file. Every result file carried over from v3.2 is byte-identical.

### Added: a gene-identity null for the atlas projections

The atlas projections in the manuscript report a Spearman ρ between factor
scores and developmental stage. A reviewer asked whether that ρ reflects the
specific genes that carry the factor weights, or merely the fact that *some*
44 weights were available to project. The previous permutation scheme only
re-labelled stages and therefore did not answer this.

`code/m26_projection_expr_matched_null.py` implements a **gene-identity null**:

1. The 44 leading weights of a factor are selected as in the main analysis
   (top 44 by |w|).
2. Those 44 weights are reassigned to 44 surrogate genes drawn **without
   replacement from the same atlas expression decile** (ten rank bins of mean
   E0–E10 expression), so the null preserves the expression level of the genes
   that carry the signal.
3. All remaining 2,508 weighted genes **keep their own weights fixed** — only
   the identity of the 44 leading weights is randomised. The estimator is
   therefore of exactly the same form as the observed statistic, which is why
   observed mode reproduces the manuscript value rather than a subset
   approximation.
4. Stage pseudobulk ρ is recomputed for each of 10,000 permutations (seed 42);
   the two-sided empirical P is the fraction of null |ρ| at least the observed
   |ρ|.

`processed/m4_mofa/m26_projection_expr_matched_null_v3.csv` stores the result
for all six projections (Supplementary Table S5v):

| Projection | Factor | Observed ρ | Null median | Empirical P | Survives null |
| --- | --- | --- | --- | --- | --- |
| RNA | F4 | +0.873 | +0.855 | 0.0001 | yes |
| METH | F6 | −0.945 | −0.927 | 0.124 | no |
| METH | F2 | −0.773 | −0.782 | 0.967 | no |
| METH | F3 | +0.700 | +0.218 | 0.0003 | yes |
| RNA | F3 | +0.727 | +0.673 | 0.123 | no |
| RNA | F1 | +0.936 | +0.918 | 0.421 | no |

Values are rounded to three decimals, matching Supplementary Table S5 and the
Results text; the CSV stores four (F4 observed ρ = 0.8727).

Two of six projections survive the gene-identity null (F4 and the methylation
F3). Note that the null median sits close to the observed ρ for F1, F2 and
METH-F6: for those factors a randomly chosen expression-matched gene set
projects onto the developmental axis about as well as the factor's own leading
weights, which is why they do not survive. Only F4 additionally survives the
PA/IVF comparison, which is why the manuscript describes F4 alone as a program
and reports the F6 factor-level trajectory as descriptive.

### Reproducible from the archive, without editing paths

The script resolves its inputs relative to its own location
(`<root>/code/` → `<root>/processed/`), so the extracted archive runs as is;
the `M26_BASE` environment variable overrides the location if needed. The atlas
expression submatrix it reads is shipped as
`processed/m26_atlas_expr_E0E10_weighted.csv` (829 E0–E10 cells × 2,552
weighted genes, 33 MB). It was trimmed from the full atlas matrix solely to
keep the archive small: the full matrix is 238 MB, and the script touches no
gene or cell outside this block, so the result is unchanged.

Verified before release: extracting the archive into an empty directory and
running `python code/m26_projection_expr_matched_null.py` there reproduces
`m26_projection_expr_matched_null_v3.csv` **byte for byte** (about 80 s,
10,000 permutations × 6 projections × 2 nulls).

### Added: a traceable embryo-level summary table

`code/make_embryo_level_summary.py` derives
`processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/embryo_level_summary_v3.csv`
from the two stored upstream files
(`geneset_test_embryo_pseudobulk_nbglm_v3.csv`,
`bootstrap_ci_summary_nbglm_v3.csv`), both of which are in this archive. Its
purpose is provenance: the Benjamini–Hochberg column is the only quantity in
that table not stored upstream, so the script makes every gene-set P value
printed in the manuscript traceable to either a stored file or a re-runnable
script.

| Gene set | Mapped | Mean log2FC | 95% CI | Empirical P | BH-adjusted P |
| --- | --- | --- | --- | --- | --- |
| F1 | 32 | −4.284 | −6.984 to −3.469 | 0.0509 | 0.1018 |
| F2 | 42 | −0.831 | −1.500 to 0.338 | 0.4971 | 0.6627 |
| F4 | 32 | −13.237 | −15.388 to −11.664 | 0.0001 (floor) | 0.0004 |
| F6 | 36 | −0.204 | −0.924 to 0.299 | 0.8821 | 0.8821 |

`python code/make_embryo_level_summary.py --check` re-derives the table into
memory and compares it against the stored file instead of overwriting it; this
check passes on the extracted archive.

The F4 empirical P is at the resolution floor of 10,000 permutations
(`p_is_floor = True`, 1/10,000), which is why the manuscript writes
"< 0.0001" rather than an exact point value.

### Metadata updated

`README.md` and `CITATION.cff` now carry the revised manuscript title and list
v3.3 in the version history. The title changed from the plural
"candidate maternal-associated modules" to a singular focus on the one module
that survives both the null and the PA/IVF comparison:
*Multi-omics profiling of porcine GV oocytes identifies a candidate
RNA-dominant module reduced in parthenogenetic embryos.*

## Unchanged

All v3.2 content is carried over byte-identically, including the corrected F1
stability tables, the archived factor weights of all eleven fitted models, the
MOFA+ input matrices, and every figure-generating script. No analysis
conclusion other than the two additions changed, and no previously published
number was revised.
