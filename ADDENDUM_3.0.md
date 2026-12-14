# ADDENDUM 3.0 — 2026-12-14

This is the first public release of the archive, shipped as **3.0**. It supersedes every
earlier build. Those were internal drafts under v-prefixed labels (`v3.1` … `v3.7`); only one
of them, `v3.4`, was ever deposited; this release supersedes it, but the record stays online
at 25053072 because Zenodo does not let a published record be removed from an account (§9).
The release label is therefore a fresh start and does not order against the draft
labels — `3.0` is the first release, not a step below `v3.4`.

**Archive size:** 458 entries, listed by `MANIFEST.csv` except the manifest itself (457 rows).

## 1. What this archive contains, and how its names work

The archive carries the inputs, results and scripts of the **primary** MOFA+ fit that the
manuscript reports: seven factors fitted on RNA as `ln(CPM+1)` over a 2,552-gene denominator
and methylation as gene-span keep-zero values (12 genes with no CpG coverage held as missing,
not imputed), with the six gene sets and the frozen 2,552-gene list.

File-name suffixes inside the archive are **not** the release version:

| Suffix | Meaning | Status |
|---|---|---|
| `_primary`, `_primary_v2` | the fit the manuscript reports | current |
| `_v2`, `_v3` | **modelling rounds**, i.e. the earlier fit iterations | kept, `current=false` where a primary sibling exists |
| `_SUPERSEDED` | an interval definition known to be wrong (off-by-one gene span) | kept as the correction record |
| directory `.../embryo_pseudobulk_deseq2_v3/` | a modelling-round directory name | its files are primary analyses and `current=true` |

The `_vN` files are not stale leftovers: the figure builders import them, and they are the
substance of Supplementary Tables S14 and S15. They stay so that the sensitivity
constellation can be recomputed. `MANIFEST.csv` says which file is current for each quantity;
that column, not the file name, is the authority.

## 2. Why the archive had to be rebuilt

Earlier drafts described the **submitted** fit, while the manuscript reports the **primary**
fit. Nothing bridged the two, and the gap was total: a grep of the previous draft for any path
containing `primary` returned **0 hits**.

The root cause was a split working tree, not a lost file. The drafts were assembled from the
repository tree, while every primary result was written to the analysis tree; the two diverged
by 783 files. The Supplementary Tables name result files in their `Source` columns, and
eighteen of them were absent from the draft archive — including every file that carries a
headline quantity:

| Cited by | File | In the previous draft |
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

All nineteen of these files now resolve by name inside the archive.

## 3. What was added

Relative to the previous draft: 98 new entries, 5 rewritten in place, 6 removed, and
`MANIFEST.csv` regenerated.

| Path | Entries | Content |
|---|---|---|
| `processed/m4_mofa/primary_v2/` | 12 | weights, factor scores, r2, both input views, 7×7 mapping, six-set LOFO, posterior arrays, input summary |
| `processed/m4_mofa/**/*primary*` (outside the row above) | 36 | gene-set permutation, all-zero-in-PA accounting, GO, cross-species, donor, CpG |
| `processed/m4_mofa/cpg_matched_analysis_primary/` | 2 | matched-background medians + the null distribution |
| `processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/` | 18 | SRR→embryo map, pseudobulk counts, NB2 GLM fit, per-set bootstrap CI |
| `processed/perturbation/` | 5 | six-regulator perturbation with both nulls, perturbation vectors, PA-direction table |
| `processed/pins/` | 2 | frozen 2,552-gene list + its reproducibility verdict |
| `code/primary_v2/` | 15 | the script that produced each primary number |
| `processed/m5_stage_corrected/` | 5 | corrected-stage displacement chain (per-cell, stage, embryo, tests, excluded mappings) |
| `code/m5c_corrected_stage_displacement.py` | 1 | regenerates the corrected chain |
| `MODEL_LINEAGE.md`, `ADDENDUM_3.0.md` | 2 | which file belongs to which fit; this document |
| **total** | **98** | |

Rewritten in place (5): `README.md`, `CITATION.cff`, and the three files the stage-encoding
correction replaces (§6). The stage-adjusted DESeq2 tables behind Table 2 and Table S9
(`processed/deseq2/m15_deseq2_*.csv`) were already present and are unchanged.

Removed (6): `ADDENDUM_v3.1.md` … `ADDENDUM_v3.6.md`. They are diffs against drafts no reader
can obtain, and an archive labelled 3.0 that ships a `v3.7` addendum contradicts itself on the
first page. This is the only addendum; the six remain in the repository tree.

## 4. `current` column: the rule

An earlier draft assigned `current=true` to the numerically highest `_vN` in a stem family.
Under that rule `weights_RNA_v3.csv` is current and `weights_RNA_primary.csv` — the file the
manuscript uses — is not. The rule is primary-aware:

1. if a stem has a `_primary` member, that member is current and every `_vN` sibling is not;
2. if several `_primary` members exist, the highest `_primary_vN` wins;
3. otherwise the earlier rule applies (highest `_vN`, unsuffixed stale when a `_vN` exists).

Result: **80** primary-flagged entries carry `current=true`; **38** entries carry
`current=false`, each either a `_vN` sibling of a primary file, an earlier fit, or explicitly
`SUPERSEDED`; `current=true` overall: **419 of 457** manifest rows.

**A `current=false` flag is not a delete.** See §1.

## 5. What is still not reproducible end-to-end

`processed/pins/gene_set_2552_repro.json` records the four-step attempt to rebuild the
2,552-gene feature list from archived inputs:

| Step | Verdict |
|---|---|
| 3,000 most variable RNA genes (variance over 1,833 atlas cells) | reproduces, 3,000/3,000 identical |
| symbol-level join to the methylation matrix | 2,818 candidates (+182 genes absent from the BED) |
| symbol coverage | 59 genes have no symbol (upper bound 2,877) |
| CpG-coverage gate | **not reproducible from archived inputs** — needs the 44 CGmap files |

The list is therefore shipped frozen, with its md5 pinned, rather than described as
rebuildable. Stating this is better than implying a reproducibility the archive cannot deliver.

## 6. Correction of the atlas stage encoding in the OT displacement analysis

A reviewer asked why Figure 9B compares in vitro 1- to 8-cell embryos with atlas stages E2–E5,
observing that E4 and E5 are morulae. Checking the atlas annotation against our own stage table
showed the table was wrong, not the measurement.

GSE168106 encodes oocyte = E0, zygote = E1, 2-cell = E2, **4-cell and 8-cell = E3**, early
morula = E4 and late morula = E5. The original script had used
`{'1C':'E2','2C':'E3','4C':'E4','8C':'E5'}`, i.e. one stage too late for every sample, which is
also why the earlier figure appeared to show a monotone decline across the cleavage stages.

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
`regenerate_fig_s13_waddington.py` now takes the stage pairing from an explicit list rather
than from `groupby` order — the same silent-failure mode that produced the original figure.
`m5_ot_vivo_fate.csv` is byte-identical to the earlier release, which is the check that only
the mapping, and nothing else, moved.

The conclusion is unchanged where it matters: both in vitro groups lie above the in vivo
reference and IVF and PA do not differ. What changes is where the excess sits — it is
concentrated at the 1- and 2-cell stages and much smaller at the 4- and 8-cell stages, rather
than being a difference that grows across cleavage. Two limits are stated in the manuscript:
the E1 reference is six cells from a single donor, and 4C and 8C share the E3 reference.

## 7. Figure 9B panel naming: displacement is not a transport cost

The panel was titled "OT displacement". Displacement here is not a cost: the code computes
`sqrt(mean(sum((X_ref - z)**2)))`, an RMS Euclidean distance to the paired in vivo stage in the
standardised Harmony space, while the optimal transport enters only through the Sinkhorn
couplings that produce the fate distributions. The panel is now titled "Harmony space" with
y axis "RMS distance (a.u.)". The manuscript legend defines the metric, and Methods states that
the 1,910-cell recomputation (backbone rebuilt without the 41 GSE164812 query profiles) tests
that dependence for the fate-entropy trajectory only, because displacement was reported from
the archived 1,955-cell embedding and was not recomputed.

Only `code/regenerate_fig_s13_waddington.py` changes for this — `RESULT_GLOBS` already carries
both modelling matrices (`processed/m4_mofa/primary_v2/rna_view_cpm.csv`,
`meth_view_keep0.csv`), so no new data was needed. Numbers are unchanged: 11.73 ± 1.38 /
11.35 ± 1.76 / 10.06 ± 2.60 (n = 118), embryo-level P = 0.39.

## 8. Figure 9B: individual cells and intervals

Panel B used to draw three lines of means and nothing else: no individual cells, no interval,
no per-stage n. Every in vitro group holds 3–9 cells from 1–3 embryos, and that was invisible
on the figure. The panel now plots

- one symbol per profiled cell (jitter ± 0.08, condition offset ± 0.18); the 96 in vivo cells
  appear twice, at 4C and at 8C, so their markers are drawn smaller and lighter;
- a 95% bootstrap interval of the mean for every group with at least three independent units,
  resampling **embryos** (in vitro) or **donors** (in vivo), B = 2,000, seed 42, percentile
  method;
- the same 12 group means as before, unchanged within 0.005.

Four groups are shown as individual cells only, because an interval is degenerate there: the
IVF and PA 8-cell groups each derive from a single embryo, in vivo E1 from a single donor, and
E2 from two. The legend states this. The interval computation lives in
`code/regenerate_fig_s13_waddington.py`, which reads `processed/m5_ot_displacement.csv`, so the
panel depends on no unshipped table. No image files are shipped.

Two limits are now visible on the panel rather than only in the text: the in vivo E3 interval
spans [9.12, 13.94] across three donors, wider than the difference between compartments, and
the PA 1-cell mean (8.77) rests on three embryos spanning 6.28–10.11. The manuscript's wording
— the excess is concentrated at the 1- and 2-cell stages and much smaller at the 4- and 8-cell
stages — is unchanged, and remains the honest description.

## 9. Relationship to the earlier drafts

| Draft label | What it was | Deposited? |
|---|---|---|
| `v3.0` … `v3.3` | internal builds, 261–297 entries | no |
| `v3.4` | internal build, 304 entries | **yes — record 25053072, superseded here but still online** |
| `v3.5`, `v3.6` | internal builds, 310 and 366 entries | no |
| `v3.7` | internal build, 464 entries, never completed | no |
| **`3.0`** | **this release, 458 entries** | this deposit |

No earlier build is citable; readers arriving from the manuscript need only this one. The
draft addenda are therefore not shipped (§3), and `MODEL_LINEAGE.md` — which maps each file to
the fit it belongs to — carries the history that matters for recomputation.

## 10. Verification performed

- `testzip` clean; 458 entries. The exact byte count and md5 of this zip are deliberately
  **not** written inside this document: an archive cannot contain its own checksum without
  going stale on the next repack. They are recorded outside the archive, in
  `_v3_release/RELEASE_LOG.md` and `_v3_release/_audit_30_zenodo.txt`;
- every entry except `MANIFEST.csv` matches its live source byte-for-byte (457 of 458; the
  exception is generated, and is regenerated from the archive payload rather than from the
  working tree, so a file added to the tree after packing cannot silently appear as archived);
- exactly one addendum ships, and no `ADDENDUM_v3.*.md` remains — asserted in the build, not
  checked by eye;
- the nineteen files in §2 resolve by name;
- the displacement table holds 159 rows with E1–E3 references only; the `stage_map` is
  asserted to contain 4C→E3 and 8C→E3 and to contain no 4C→E4;
- `current=false` on 38 entries, none of them deleted.
