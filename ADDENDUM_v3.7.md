# ADDENDUM v3.7 — 2026-12-13

Base: v3.6 (366 entries, built 2026-12-12). v3.7 = v3.6 + 98 new entries (96 result or script files, plus
`MODEL_LINEAGE.md` and this file) with `MANIFEST.csv` regenerated. Nothing removed. 4 base entries
were rewritten in place — `MANIFEST.csv` and the three files the stage-encoding correction replaces
(`code/m5_waddington_ot.py`, `code/regenerate_fig_s13_waddington.py`, `processed/m5_ot_displacement.csv`) —
and the remaining 362 of the 366 v3.6 entries are byte-identical.

## 1. Why this release exists

v3.6 describes the **submitted** fit. The manuscript reports the **primary** fit. Nothing
bridged the two, and the gap is total: a grep of the v3.6 archive for any path containing
`primary` returns **0 hits**.

Concretely, Supplementary Tables name 28 result files in their `Source` column. Eighteen of
them are absent from v3.6, including every one that carries the manuscript's headline
quantities:

| Cited by | File | Present in v3.6 |
|---|---|---|
| Table S4, S6 | `Table_S4_gene_set_membership_primary_v2.csv` | no |
| Table S1 | `Table_S1_cpg_stats_primary.csv` | no |
| Table S2 | `cpg_primary_metrics.json`, `cpg_matched_sensitivity_primary.csv` | no |
| Table S2 | `cpg_primary_recompute.py` (script) | no |
| Table S8 | `Table_S8_cpg_depth_summary_primary.csv` | no |
| Table S8 | `cross_species_{ortholog_mapping,permutation_results}_formal_primary.csv` | no |
| Table S10 | `factor_donor_kruskal_primary.csv` | no |
| Table S12 | `perturbation_perm_6tf_primary.csv` | no |
| Table S7 | `factor_go_enrichment_primary_v2.csv` | no |
| Table S13 | `factor_mapping_7x7.csv` | no |
| Table S5(i) | `lofo_stage_six_primary.csv` | no |
| Table S5(v) | `m26_projection_expr_matched_null_primary_all14.csv` | no |
| Table S14b | `normalisation_sensitivity_F3.csv` | no |
| Table S2 | `lofo_bootstrap_summary_primary.csv` | no |
| Methods | `r2_primary.csv`, `weights_{RNA,METH}_primary.csv` | no |

The root cause is a split working tree, not a lost file: v3.6 was assembled from
`_github_push/`, while every primary result was written to `data/processed/`. The two trees
diverged by 783 files, of which this release takes the 96 result and script files the
manuscript or its Supplementary Tables actually read.

## 2. What was added

| Path | Entries | Content |
|---|---|---|
| `processed/m4_mofa/primary_v2/` | 12 | weights, factor scores, r2, both input views, 7×7 mapping, six-set LOFO, posterior arrays, input summary |
| `processed/m4_mofa/**/*primary*` (outside the rows above) | 36 | gene-set permutation, all-zero-in-PA accounting, GO, cross-species, donor, CpG |
| `processed/m4_mofa/cpg_matched_analysis_primary/` | 2 | matched-background medians + the null distribution |
| `processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/` | 18 | SRR→embryo map, pseudobulk counts, NB2 GLM fit, per-set bootstrap CI |
| `processed/perturbation/` | 5 | six-regulator perturbation with both nulls, perturbation vectors, PA-direction table |
| `processed/pins/` | 2 | frozen 2,552-gene list + its reproducibility verdict |
| `code/primary_v2/` | 15 | the script that produced each primary number |
| `processed/m5_stage_corrected/` | 5 | corrected-stage displacement chain (per-cell, stage, embryo, tests, excluded mappings) |
| `code/m5c_corrected_stage_displacement.py` | 1 | regenerates the corrected chain |
| `MODEL_LINEAGE.md`, `ADDENDUM_v3.7.md` | 2 | which file belongs to which fit; this document |
| **total** | **98** | |

The stage-adjusted DESeq2 tables behind Table 2 and Table S9 (`processed/deseq2/m15_deseq2_*.csv`) were
already present in v3.6 and are unchanged here.

## 3. `current` column: the rule changed

v3.6 assigned `current=true` to the numerically highest `_vN` in a stem family. Under that
rule, `weights_RNA_v3.csv` is current and `weights_RNA_primary.csv` — the file the manuscript
uses — does not exist. The rule is now primary-aware:

1. if a stem has a `_primary` member, that member is current and every `_vN` sibling is not;
2. if several `_primary` members exist, the highest `_primary_vN` wins;
3. otherwise the v3.6 rule applies (highest `_vN`, unsuffixed stale when a `_vN` exists).

Result: 80 primary-flagged entries marked `current=true`; 38 entries marked `current=false`,
each of them either a `_vN` sibling of a primary file, an earlier fit, or explicitly
`SUPERSEDED`. `current=true` overall: 423 of 461 manifest rows.

**A `current=false` flag is not a delete.** The v3 files are still imported by figure builders
and are the substance of Supplementary Tables S14 and S15; they stay in the archive precisely
so a reader can recompute the sensitivity constellation.

## 4. What is still not reproducible end-to-end

`processed/pins/gene_set_2552_repro.json` records the four-step attempt to rebuild the
2,552-gene feature list from archived inputs:

| Step | Verdict |
|---|---|
| 3,000 most variable RNA genes (variance over 1,833 atlas cells) | reproduces, 3,000/3,000 identical |
| symbol-level join to the methylation matrix | 2,818 candidates (+182 genes absent from the BED) |
| symbol coverage | 59 genes have no symbol (upper bound 2,877) |
| CpG-coverage gate | **not reproducible from archived inputs** — needs the 44 CGmap files |

The list is therefore shipped frozen, with its md5 pinned, rather than described as rebuildable.
Stating this is better than implying a reproducibility the archive cannot deliver.

## 5. Verification performed

- all 366 v3.6 entries present; 362 byte-identical, 4 rewritten in place
  (`MANIFEST.csv`, `code/m5_waddington_ot.py`, `code/regenerate_fig_s13_waddington.py`, `processed/m5_ot_displacement.csv`), 0 missing;
- `testzip` clean; 464 entries, 42.1 MB. The exact byte count and md5 of the deposited
  zip are deliberately **not** written inside this document: an archive cannot contain its
  own checksum without going stale on the next repack. They are recorded outside the
  archive, in `_v3_release/RELEASE_LOG.md` and `_v3_release/_audit_v37_zenodo.txt`;
- the 28 files cited in Supplementary Tables now resolve to an archive path, checked by name;
- `MANIFEST.csv` regenerated from the archive payload, not from the working tree, so a file
  added to the tree after packing cannot silently appear as archived.

## 6. Correction of the atlas stage encoding in the OT displacement analysis (2026-12-13)

A reviewer asked why Figure 9B compares in vitro 1- to 8-cell embryos with atlas stages E2–E5,
observing that E4 and E5 are morulae. Checking the atlas annotation against our own stage table
showed the table was wrong, not the measurement.

GSE168106 encodes oocyte = E0, zygote = E1, 2-cell = E2, **4-cell and 8-cell = E3**, early
morula = E4 and late morula = E5. `m5_waddington_ot.py` had used
`{'1C':'E2','2C':'E3','4C':'E4','8C':'E5'}`, i.e. one stage too late for every sample, which is
also why the old figure appeared to show a monotone decline across the cleavage stages.

What changed:

| item | before | after |
|---|---|---|
| `stage_map` | 1C→E2, 2C→E3, 4C→E4, 8C→E5 | 1C→E1, 2C→E2, 4C→E3, 8C→E3 |
| in vivo self-reference | E2–E5 | E1–E3 |
| pooled mean displacement | IVF 10.24, PA 10.15, in vivo 8.33 (n = 233) | IVF 11.73, PA 11.35, in vivo 10.06 (n = 118) |
| IVF vs PA (embryo level) | P = 0.81 (6 vs 6, two stages) | P = 0.39 (10 vs 10, exact enumeration) |
| E4/E5 | used as 4-/8-cell equivalents | not used anywhere |

Every per-cell value was recomputed, not relabelled: displacement is the RMS distance to the
cells of the mapped in vivo stage, so the mapping is part of the measurement.
`m5c_corrected_stage_displacement.py` regenerates the per-cell table, the stage and embryo
summaries and the permutation tests (`processed/m5_stage_corrected/`), and
`regenerate_fig_s13_waddington.py` now takes the stage pairing from an explicit list rather than
from `groupby` order — the same silent-failure mode that produced the original figure.
`m5_ot_vivo_fate.csv` is byte-identical to the previous release, which is the check that only
the mapping, and nothing else, moved.

The conclusion is unchanged where it matters: both in vitro groups lie above the in vivo
reference and IVF and PA do not differ. What changes is where the excess sits — it is concentrated
at the 1- and 2-cell stages and much smaller at the 4- and 8-cell stages, rather than being a
difference that grows across cleavage. Two limits are stated in the manuscript: the E1 reference
is six cells from a single donor, and 4C and 8C share the E3 reference.

## 7. Repack before upload (same version number, 2026-12-13 22:12)

v3.7 was first assembled at 12:39 on 2026-12-13. The stage-encoding correction (§6) was made at
21:06, after that. v3.7 has never been deposited — there is no Zenodo record for it — so the
archive was repacked in place under the same version number rather than bumped, and the 12:39
build is kept locally as `_archive_20261213_v37_preZ11E/Porcine-MZT-multiomics-v3.7__built1239.zip`
(md5 `ab8e91ba0eccbecb3e1a830867cf6e91`, 458 entries).

Why a repack was necessary rather than optional: `code/m5_waddington_ot.py` and
`processed/m5_ot_displacement.csv` exist in **both** the v3.6 base and the corrected tree. A build
that only adds new files would have shipped the corrected chain *beside* the old copies, and the
archive would have contained two displacement tables that disagree — one giving IVF 10.24 and
P = 0.81, the other 11.73 and P = 0.39 — with nothing in the file names to say which is which.

| item | in the 12:39 build | in this archive |
|---|---|---|
| `code/m5_waddington_ot.py` | `1C→E2, 2C→E3, 4C→E4, 8C→E5` | `1C→E1, 2C→E2, 4C→E3, 8C→E3` |
| `code/regenerate_fig_s13_waddington.py` | tick order from `groupby` | explicit `PAIRS` list |
| `code/m5c_corrected_stage_displacement.py` | absent | present (regenerates the corrected chain) |
| `processed/m5_ot_displacement.csv` | 274 rows, E2–E5 references | 159 rows, E1–E3 references |
| `processed/m5_stage_corrected/` | absent | 5 tables (per-cell, stage, embryo, tests, excluded mappings) |

`processed/m5_stage_matched/` and `code/m5b_stage_matched_displacement.py` are still in the archive
— they are the analysis that answered the stage-matching objection with the *wrong* encoding — but
they are now `current=false` in `MANIFEST.csv` and labelled as superseded, so a reader who follows
the tables to the archive is not handed the retracted numbers as if they were current.

Verification before writing the zip (`check_payload()` in `build_v37_release.py`): every entry
either matches its live source byte-for-byte (463 of 464; the exception is `MANIFEST.csv`, which is
generated) or is a v3.6 historical file with no live counterpart; the displacement table is
asserted to hold 159 rows and only E1–E3 references; the `stage_map` is asserted to contain
4C→E3 and 8C→E3 and not 4C→E4.

## 8. Figure-panel naming fix, same version (2026-12-14 00:20)

An independent audit of the review pack found that the Fig. 9B panel was titled "OT displacement".
Displacement is not a transport cost: the code computes `sqrt(mean(sum((X_ref - z)**2)))`, an RMS
Euclidean distance to the paired in vivo stage in the standardised Harmony space, while the optimal
transport enters only through the Sinkhorn couplings that produce the fate distributions. The panel
is now titled "Harmony space" with y axis "RMS distance (a.u.)"; the figure legend in the manuscript
defines the metric, and Methods now states that the 1,910-cell recomputation (backbone rebuilt without
the 41 GSE164812 query profiles) tests that dependence for the fate-entropy trajectory only, because
displacement was reported from the archived 1,955-cell embedding and was not recomputed.

Only `code/regenerate_fig_s13_waddington.py` changes in this archive — `RESULT_GLOBS` already carries
both modelling matrices (`processed/m4_mofa/primary_v2/rna_view_cpm.csv`, `meth_view_keep0.csv`), so
the archive needed no new data. Numbers are unchanged: 11.73 ± 1.38 / 11.35 ± 1.76 / 10.06 ± 2.60
(n = 118), embryo-level P = 0.39.

## 9. Figure 9B: individual cells and intervals, same version (2026-12-14 08:00)

An external audit of the review pack made the point that panel B drew three lines of means and
nothing else: no individual cells, no interval, no per-stage n. Every in vitro group holds 3-9
cells from 1-3 embryos, and that was invisible on the figure. The panel now plots

- one symbol per profiled cell (jitter ± 0.08, condition offset ± 0.18); the 96 in vivo cells
  appear twice, at 4C and at 8C, so their markers are drawn smaller and lighter;
- a 95% bootstrap interval of the mean for every group with at least three independent units,
  resampling **embryos** (in vitro) or **donors** (in vivo), B = 2,000, seed 42, percentile method;
- the same 12 group means as before, unchanged within 0.005.

Four groups are shown as individual cells only, because interval is degenerate there: the IVF and
PA 8-cell groups each derive from a single embryo, in vivo E1 from a single donor, and E2 from two.
The legend states this. The interval recomputation is inside
`code/regenerate_fig_s13_waddington.py`, which reads `processed/m5_ot_displacement.csv`, so the
panel does not depend on any unshipped table. The figure is not part of this archive (no image
files are shipped); only the script that draws it and the table it reads.

Two limits are now visible on the panel rather than only in the text: the in vivo E3 interval spans
[9.12, 13.94] across three donors, which is wider than the difference between compartments, and the
PA 1-cell mean (8.77) rests on three embryos spanning 6.28-10.11. The manuscript's wording — the
excess is concentrated at the 1- and 2-cell stages and much smaller at the 4- and 8-cell stages —
is unchanged, and remains the honest description.
