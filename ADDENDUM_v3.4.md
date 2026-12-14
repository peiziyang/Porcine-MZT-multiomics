# ADDENDUM v3.4 — reproducibility audit of the reported sensitivity numbers

**Release date:** 2026-12-10
**Base:** v3.3 (`Porcine-MZT-multiomics-v3.3.zip`, md5 `784ba3b338bc087105baf359b084f8fa`)
**Scope:** additive plus three text corrections. **No analysis conclusion changes.**
Every file present in v3.3 is byte-identical in v3.4 unless listed below.

---

## Why this release exists

Before submission the manuscript was audited the way a reviewer would audit it:
extract v3.3 into an empty directory, run every script from scratch, and check
each number quoted in the text against a file inside the archive. 167 scripts
were compiled and run in three batches on a clean extraction. The text numbers
held up — with three exceptions where the archive did not contain the file that
produces them. Those three gaps are closed here.

The three gaps were:

1. **No v3 cross-view correlation table.** The abstract, Results, Fig. 1 legend
   and Supplementary Table S4 all quote a maximum RNA–methylation weight
   correlation of |r| = 0.132 (F2). The only cross-view table shipped was
   `factor_cross_view_v2.csv`, which belongs to the **superseded v2 factor
   model** (F1 = 0.837, F2 = 0.022, F5 = 0.131). A reader checking the archive
   would fail to reproduce 0.132 and could reasonably mistake the maximum for
   F5. The number itself was never wrong — recomputing it from the deposited v3
   weights gives 0.132025 at F2 — but it was unverifiable from the archive.
2. **No source file for the factor-number variance sensitivity.** Methods quotes
   RNA-view variance explained at three, five, seven and nine factors. No script
   and no table in v3.3 produced those percentages.
3. **No tabulated gene-set recovery.** Methods quotes the 44-gene recovery at
   each factor count, and across the five leave-one-stage refits. The weights of
   all eleven fitted models are archived in `stability_all_factors_v3.npz`, so
   the numbers were recomputable, but only by hand.

---

## 1. New files

### 1.1 Scripts (`code/`)

| Script | Produces | Runtime |
| --- | --- | --- |
| `m14b_cross_view_v3.py` | `processed/m4_mofa/factor_cross_view_v3.csv` | < 5 s, reads shipped weights only |
| `verify_44gene_set_recovery_v3.py` | `processed/m4_mofa/geneset_test/Table_S_recovery_44gene.csv` | < 5 s, reads shipped `.npz` only |
| `m13c_nfactors_variance_sensitivity_v3.py` | `processed/m4_mofa/nfactors_variance_sensitivity.csv` | ~7 min (refits the model four times) |

All three resolve paths relative to the archive root and run unedited after
extraction (`python code/<script>.py`). The first two need no training, so the
two headline tables can be regenerated on any machine without mofapy2.

### 1.2 Tables (`processed/m4_mofa/`)

| Table | Content |
| --- | --- |
| `factor_cross_view_v3.csv` | Seven rows, one per factor: RNA–methylation weight Pearson *r*, p value, \|r\|, n = 2,552 genes |
| `nfactors_variance_sensitivity.csv` | Four rows (3/5/7/9 factors): RNA and methylation total variance explained, plus the per-factor breakdown |
| `geneset_test/Table_S_recovery_44gene.csv` | Nine refits × four gene sets: recovered genes out of 44, plus the correlation of the matched factor column to the deposited model |

---

## 2. Cross-view correlations — number confirmed, one wording error fixed

`factor_cross_view_v3.csv` reproduces Supplementary Table S4 **digit for digit**:

| Factor | r (v3 weights) | p | Table S4 |
| --- | --- | --- | --- |
| F1 | +0.035119 | 0.07610 | 0.0351 / 0.0761 |
| F2 | +0.132025 | 2.147e-11 | 0.1320 / 2.147e-11 |
| F3 | +0.021477 | 0.27811 | 0.0215 / 0.2781 |
| F4 | −0.009144 | 0.64429 | −0.0091 / 0.6443 |
| F5 | +0.013657 | 0.49044 | 0.0137 / 0.4904 |
| F6 | +0.036003 | 0.06899 | 0.0360 / 0.06899 |
| F7 | +0.019343 | 0.32870 | 0.0193 / 0.3287 |

So the shipped table and the manuscript agree. What did need fixing was **two
sentences in which 0.132 sat immediately after F1**, so that it read as F1's own
correlation. F1's correlation is 0.0351; 0.132 belongs to F2. Both sentences were
rewritten in v3.4 (abstract and the F1 paragraph of Results); the other four
mentions already carried the "(F2)" qualifier and were left untouched.

Note that the legacy `factor_cross_view_v2.csv` is still in the archive and still
says F1 = 0.837, F2 = 0.022, F5 = 0.131 — those come from the superseded v2
rotation and are not the numbers in the manuscript. It is kept only so that the
v2→v3 comparison remains auditable; `factor_cross_view_v3.csv` is the file to
read.

---

## 3. Factor-number sensitivity — numbers corrected

### 3.1 What changed, and why

Methods previously read:

> RNA-view variance explained increased from **43.1%** (three factors) to
> **50.2%** (five) and **53.4%** (seven) and did not increase further at nine
> factors (**53.4%**).

Refitting under the final specification in v3.4 gives:

| Factors | RNA variance explained | Methylation variance explained |
| --- | --- | --- |
| 3 | **43.206%** | 75.091% |
| 5 | **50.297%** | 77.046% |
| 7 | **53.646%** | 80.360% |
| 9 | **53.680%** | 84.138% |

The gain from seven to nine factors is **+0.034 percentage points**, i.e. the
substantive claim — that nine factors buy nothing — is unchanged and is in fact
better supported than before. But none of the four old percentages matched any
number the archive can produce: not the refit series, and not the deposited
model either. The deposited seven-factor model totals **53.5432%** RNA variance
(`mofa_multiomics_r2_per_view_v3.csv`), which rounds to 53.5, not 53.4.

Methods, the same sentence in the response to reviewers, and the marked-up
manuscript now read:

> RNA-view variance explained increased from **43.2%** (three factors) to
> **50.3%** (five) and **53.6%** (seven), with no meaningful further gain at nine
> factors (**53.7%**; **+0.03 percentage points**).

### 3.2 Why the reported value is 53.6 and not 53.5

Because the two are different fits of the same specification:

- **53.5432%** is the **deposited** seven-factor model, the one whose weights,
  scores, variance decomposition and figures ship in this archive. This is the
  number to use when referring to *the model*.
- **53.646%** is the **refit** produced by
  `m13c_nfactors_variance_sensitivity_v3.py`, trained in the same run as the
  three-, five- and nine-factor refits. The sensitivity series is reported from
  this single run so that all four values are internally consistent; mixing one
  deposited value with three refitted values would put a 0.1 pp step into a
  comparison whose whole point is a 0.03 pp difference.

MOFA+ stochastic variational inference is **not bit-reproducible across machines
or library builds**, even at a fixed seed: weights agree to r > 0.999 between
runs, but variance explained typically moves by 0.1–0.2 percentage points and a
factor's 44-gene set can shed or gain one or two members. Independent refits on
other hardware will therefore land near 53.6 ± 0.2, not on 53.6 exactly. The
claim in the manuscript rests on the ordering (three ≪ five < seven ≈ nine) and
on gene-set recovery, not on the second decimal.

Within one machine and one library build the run *is* reproducible: re-running
`m13c_nfactors_variance_sensitivity_v3.py` on the extracted archive returned
43.206308 / 50.296652 / 53.646444 / 53.680267% and rewrote
`nfactors_variance_sensitivity.csv` byte for byte identically to the shipped
copy (md5 `aef1a72bb038b6df9987ec6368882904`). The ±0.2 pp caveat applies to
*other* machines, which is the situation a reviewer reproducing this work will
be in.

---

## 4. Gene-set recovery — nine numbers now tabulated

`Table_S_recovery_44gene.csv`, top 44 genes by absolute weight, scored in each
factor's dominant view (F1 and F6 methylation, F2 and F4 RNA):

| Model | F1 | F2 | F4 | F6 | Methods quote |
| --- | --- | --- | --- | --- | --- |
| 3 factors | 10 | **36** | 13 | 2 | lowest, *at most 36* |
| 5 factors | 43 | 38 | 41 | 39 | intermediate, *38–43* |
| 7 factors | 43 | 42 | 43 | 43 | highest, *42–43* |
| 9 factors | 42 | 42 | 43 | 40 | intermediate, *38–43* |
| minus AF1 | 39 | 42 | 40 | 44 | |
| minus AF2 | 25 | 24 | 35 | 38 | |
| minus AF3 | 27 | 18 | 20 | 42 | |
| minus AF4 | **15** | 8 | 28 | 7 | F1 range *15–39* |
| minus AF5 | **15** | 21 | **30** | 12 | F4 range *20–40* |

Every value quoted in Methods is reproduced. Note that `at most 36` refers to
the **best** of the four sets at three factors (F2), not the worst: F1, F4 and F6
collapse to 10, 13 and 2.

Factors are matched between a refit and the deposited model by the absolute
Pearson correlation of their weight vectors within the factor's dominant view,
taking the arg-max column. `--hungarian` switches to a one-to-one assignment and
writes a parallel `_hungarian` table; the arg-max convention is the one under
which the manuscript numbers were produced.

---

## 5. What was checked and did not change

The following were recomputed from the archive during the same audit and match
the manuscript to the last printed digit. They are listed so that a future
reader does not have to repeat the exercise:

- `m3_ivf_vs_pa_results.csv` — 12 columns, every numeric cell identical (max
  absolute difference 0.000e+00); 104 down, 15 up, 6,741 not significant.
- Table 1 (cross-species permutation) and Table 2 (cell level and embryo level,
  including the bootstrap intervals and both p-value columns).
- Atlas projections: RNA-F4 ρ = +0.8727 (P = 4.5e-04), RNA-F1 ρ = +0.9364
  (P = 2.2e-05), METH-F6 ρ = −0.9455.
- Leave-one-follicle-stage-out maximum |ρ| deviation 0.042424 (F4).
- Supplementary Table S5(v) — all six projection nulls.
- Genome-wide promoter-CpG Mann–Whitney P = 0.0021763.
- GO enrichment: 608 tests, minimum q = 0.056864, none below 0.05.
- ZGA-TF comparison: 100 tests, none below FDR 0.05.
- Atlas 1,910 cells; 32 GV oocytes; 829 E0–E10 cells; 54 GSE234116 cells.

Out of scope for this audit and unchanged: no figure was redrawn for v3.4.

---

## 6. File changes relative to v3.3

| Status | Path |
| --- | --- |
| added | `code/m14b_cross_view_v3.py` |
| added | `code/verify_44gene_set_recovery_v3.py` |
| added | `code/m13c_nfactors_variance_sensitivity_v3.py` |
| added | `processed/m4_mofa/factor_cross_view_v3.csv` |
| added | `processed/m4_mofa/nfactors_variance_sensitivity.csv` |
| added | `processed/m4_mofa/geneset_test/Table_S_recovery_44gene.csv` |
| added | `ADDENDUM_v3.4.md` |
| replaced | `README.md` (v3.4 entry in the version history) |
| replaced | `CITATION.cff` (version and abstract) |
| replaced | `code/m13b_mofa_v3_fixed.py` (WARNING block in the docstring) |
| replaced | `.gitignore` (release archives and raw binaries) |

Seven files were added and four replaced; the remaining 293 entries are
byte-identical to v3.3 and none was deleted (297 → 304 entries).

The last two rows are the two v3.3 leftovers. `m13b_mofa_v3_fixed.py` is the
producer script for the released MOFA+ model, and v3.3 shipped the copy written
**before** the WARNING block was added to its docstring — the warning existed only
in `README.md`, i.e. the one place a user refitting the model was least likely to
read. The docstring now carries it. `.gitignore` gained the patterns that keep
release archives and raw sequencing binaries out of git; it has no effect on any
analysis. Both are documentation-level changes: the executable content of
`m13b` is unchanged apart from the docstring, and no processed table moved.

### Manifest note on the manuscript side

The manuscript, the marked-up manuscript and the response to reviewers each
carry the corrected sensitivity sentence, and the abstract and F1 paragraph no
longer attach 0.132 to F1. Those are Word files delivered with the submission
and are not part of this archive. Supplementary Table S5 was **not** restructured:
it keeps its original (i)–(v) layout, and the factor-number variance sensitivity
is documented here and in `nfactors_variance_sensitivity.csv` rather than as a
new sub-table, because the supplementary Word file could not be render-verified
on the machine that produced this release.
