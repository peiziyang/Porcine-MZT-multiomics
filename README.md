# Porcine-MZT-multiomics

Analysis code and processed data accompanying the manuscript:

> Liu S, Liu Z, Pei Y. *Multi-omics profiling of porcine GV oocytes identifies a candidate RNA-dominant module reduced in parthenogenetic embryos.* Theriogenology (revision under review, manuscript THERIO-D-26-01264).

## Overview

This repository provides the reproducible analysis code and intermediate/processed
result tables for a multi-omics reanalysis of porcine preimplantation development.
We integrated matched single-oocyte transcriptomic and DNA-methylation profiles
with multi-omics factor analysis (MOFA+), projected the inferred modules onto a
single-cell developmental atlas, and cross-compared them with an independent
parthenogenetic (PA) / *in vitro* fertilization (IVF) bulk RNA-seq cohort.

## Version 3.0 (primary model)

This release (3.0) accompanies the revised manuscript and ships the **primary**
MOFA+ fit — the fit every number in the manuscript comes from. Seven factors;
RNA view = ln(CPM+1) with the library size taken as the sum of the 2,552 analysed
genes; methylation view = gene-span CpG methylation with true zeros retained and
the 12 uncovered cells left as NA rather than imputed; spike-and-slab priors with
ARD on the weights; 1,000 iterations; seed 42. Per-factor variance explained
(`processed/m4_mofa/primary_v2/r2_primary.csv`):

| Factor | Leading view | R² in that view | Other view | Role |
| --- | --- | --- | --- | --- |
| F1 | methylation | 61.0% | 0.01% | leading methylation factor |
| F2 | RNA | 20.0% | 0.9% | sequencing-depth axis (R² = 0.723 on depth) |
| F3 | RNA | 14.5% | 0.002% | RNA-informative; 35 of its 44 top weights are negative, so the score *falls* as the corresponding transcripts rise |
| F4 | methylation | 12.9% | 0.05% | stage-increasing RNA program spanning the ZGA window, reduced in PA embryos |
| F5 | RNA | 5.0% | 0.04% | RNA-informative |
| F6 | methylation | 4.2% | 0.01% | secondary methylation factor |
| F7 | methylation | 2.0% | 0.005% | secondary methylation factor |

Total variance explained: 81.1% methylation, 39.6% RNA.

**Read the `_primary` files.** Every quantity in the manuscript resolves to a file
whose name contains `primary`: `processed/m4_mofa/primary_v2/` (weights, factor
scores, R², both input views, the 7 × 7 factor mapping, six-set leave-one-factor-
out, posterior arrays), `processed/m4_mofa/**/*_primary*.csv`,
`processed/m4_mofa/geneset_test/Table_2_primary.csv`,
`processed/perturbation/*_primary*.csv`, and the scripts in `code/primary_v2/`.
`MANIFEST.csv` marks each file with `current`.

Three earlier fits stay in the archive, all marked `current=false`, and none of
them reproduces a manuscript number: the **v3** fit (`*_v3` files) submitted with
the previous revision, the **v2** fit (`*_v2` files) from the original
submission, and the **pre-correction stage encoding** of the displacement
analysis (`code/m5b_stage_matched_displacement.py`,
`processed/m5_stage_matched/`). Factor numbering is *not* interchangeable between
fits — `MODEL_LINEAGE.md` maps which file belongs to which fit and which
manuscript element reads it. One legacy trap is worth naming: the v2 table
`processed/m4_mofa/factor_cross_view_v2.csv` reports F1 = 0.837 and F2 = 0.022
because that model rotated the factors differently; those are not the
manuscript's cross-view correlations. Use
`processed/m4_mofa/primary_v2/factor_mapping_7x7.csv` instead.

**These `_vN` suffixes are modelling rounds, not the release version.** The archive
is version 3.0 and still ships `_v2` and `_v3` outputs; `v3` in a file name never
means "release 3.0", and no `_vN` file was renamed when the release was renumbered.

**Version history.** Earlier archive releases were **v1.0** (2026-08-24, initial
archive) and **v2.0** (2026-09-20, original submission analysis). Between 2026-12-04 and
2026-12-14 the archive was then rebuilt as a series of **internal drafts**, labelled
`v3.0` … `v3.7`:

| Draft | Date | What it changed |
|---|---|---|
| `v3.0` | 2026-12-04 | v3 variance decomposition, embryo-level NB-GLM, formal-orthology cross-species permutation, single-ZGA-TF comparison, atlas revised to 1,910 cells with GSE164812 removed to keep SRP301735 independent |
| `v3.1` | 2026-12-07 | MOFA+ input matrices, genome-wide promoter-CpG Mann–Whitney test, stage-matched displacement and Waddington-OT sensitivity outputs |
| `v3.2` | 2026-12-10 | F1 stability tables now state which view each weight came from; archived factor weights of all eleven fitted models (`stability_all_factors_v3.npz`) so derived metrics can be recomputed without retraining |
| `v3.3` | 2026-12-10 | gene-identity null for the atlas projections (44 leading weights reassigned to expression-matched surrogates, 10,000 permutations, seed 42) and a traceable embryo-level summary that makes the BH column reproducible |
| `v3.4` | 2026-12-10 | three reproducibility gaps found by auditing the archive the way a reviewer would; adds the per-factor cross-view correlation, the factor-number sensitivity and the tabulated 44-gene recovery, each with its script. **The only draft ever deposited** (record 25053072); superseded by this release but still online, because Zenodo does not allow a published record to be deleted |
| `v3.5` | 2026-12-11 | figure-side traceability: the five tables needed to redraw Fig. 4 and Fig. 6 and to reproduce Supp. Figs. S7/S8 |
| `v3.6` | 2026-12-12 | preprocessing sensitivity made reproducible; full gene-span + keep-true-zero chain; F1 methylation variance 57.83% → 61.00% |
| `v3.7` | — | the primary fit. Never deposited: its own stage-encoding correction landed after the first build. Renumbered **3.0** and released here |

Those draft labels order amongst themselves only — `3.0` is a fresh start, so it is not
"older" than `v3.4`. The release is 3.0 because it is the first release of the primary fit,
and it is the only build a reader of the manuscript needs; the draft addenda
(`ADDENDUM_v3.1.md` … `ADDENDUM_v3.7.md`) are kept in the repository tree but are **not
shipped** inside the archive, which carries one self-contained `ADDENDUM_3.0.md`.

## Data availability

All **raw** data are publicly available and were downloaded from the following
repositories (no new sequencing was generated in this study):

| Dataset | Repository | Accession |
| --- | --- | --- |
| Matched scRNA + methylation, 32 porcine GV oocytes (5 donors) | GEO | **GSE235729** |
| Independent PA/IVF bulk RNA-seq cohort (42 samples) | SRA | **SRP301735** |
| 1,910-cell porcine preimplantation developmental atlas (GSE164812 removed under v3) | GEO | *see manuscript Methods* |

Download the raw files and place them under `data/raw/` before running the
pipeline. Sequence read alignment/quantification was performed with **salmon**
and SRA conversion with **sratoolkit** (`fasterq-dump`).

## Repository structure

```
Porcine-MZT-multiomics/
├── code/                 # analysis scripts (Python + bash)
│   └── primary_v2/       # the 15 scripts that produce the manuscript's numbers
├── processed/            # intermediate / processed result tables (CSV, TXT)
│   ├── m4_mofa/primary_v2/   # primary-model weights, scores, R², input views
│   ├── pins/                 # frozen 2,552-gene list + reproducibility verdict
│   └── m5_stage_corrected/   # corrected-stage displacement chain
├── MANIFEST.csv          # path, bytes, md5, role, current — for every entry
├── MODEL_LINEAGE.md      # which file belongs to which fit
├── ADDENDUM_3.0.md      # what this release contains, and why it was rebuilt
├── requirements.txt      # Python dependencies
├── LICENSE               # MIT
├── CITATION.cff          # citation metadata (Zenodo)
└── README.md             # this file
```

## Requirements

- Python 3.8+ (packages in `requirements.txt`)
- External command-line tools: `salmon`, `sratoolkit` (`fasterq-dump`)
- Reference genome: *Sus scrofa* Sscrofa11.1 (Ensembl)

Install Python dependencies with:

```bash
pip install -r requirements.txt
```

## Usage

### Two tiers of reproducibility

The scripts fall into two groups, and it matters which one a given script
belongs to.

**Tier 1 — runs on the archived data alone.** These scripts read only files in
`processed/` and reproduce the numbers reported in the manuscript. The entry
points for the manuscript's own quantities are all in `code/primary_v2/`:

| Manuscript quantity | Script | Stored result |
| --- | --- | --- |
| Table 2 empirical P values (expression-matched permutation, 10,000 replicates, seed 42) | `make_table2_primary.py` | `geneset_test/Table_2_primary.csv` |
| embryo-level NB2 GLM per set (six sets) | `embryo_perm_f4f5.py` (adds F4/F5 to the four-set run) | `embryo_pseudobulk_deseq2_v3/geneset_test_embryo_pseudobulk_nbglm_primary_v2.csv` |
| embryo-level bootstrap interval, B = 2,000, unit = embryo | `bootstrap_f3_primary.py` | `embryo_pseudobulk_deseq2_v3/bootstrap_ci_summary_nbglm_primary_F3.csv` |
| all-zero-in-parthenogenetic gene accounting (13 genes) | `per_set_zero_detectable.py` | `geneset_test/geneset_zero_detail_primary.csv` |
| six-set leave-one-factor-out | `lofo_stage_six_primary.py` | `m4_mofa/primary_v2/lofo_stage_six_primary.csv` |
| promoter-CpG metrics and matched background | `cpg_primary_recompute.py` | `cpg_primary_metrics.json`, `cpg_matched_analysis_primary/` |
| 2,552-gene set provenance | `reproduce_2552_gene_set.py` | `pins/gene_set_2552_repro.json` |
| seven-factor model (weights, scores, R², views) | `build_primary_model.py` | `m4_mofa/primary_v2/` |

Two scope notes on that table. `bootstrap_ci_summary_nbglm_primary_F1/F2/F4/F5/F6.csv`
are shipped as stored results, but only the F3 interval — the one the manuscript
prints in the text — ships with the script that recomputes it; the other five were
produced by the same six-set run and are not separately re-derivable from this
archive. `code/primary_v2/m16d_nbglm_embryo_primary.py` is kept only because the
six-set files were built on top of it: it is the **four**-set run (F1/F2/F3/F6),
its header says so, its output file names carry a `__SUPERSEDED` suffix, and
re-running it will not reproduce the manuscript's values.

The displacement analysis is `code/m5c_corrected_stage_displacement.py` against
`processed/m5_stage_corrected/`; the figure script is
`code/regenerate_fig_s13_waddington.py`. Its Fig. 9B panel recomputes the
per-stage cell counts, the embryo/donor-resampled bootstrap intervals and the
individual-cell scatter from `processed/m5_ot_displacement.csv`, so nothing on
that panel depends on an unshipped table.

Supporting checks that still read the v3 fit are retained unchanged — the 44-gene
set recovery across the nine archived refits
(`verify_44gene_set_recovery_v3.py`), the factor-number variance sensitivity,
which refits the model four times and therefore needs `mofapy2`
(`m13c_nfactors_variance_sensitivity_v3.py`), the cross-species permutation of
the formal orthology mapping (`recompute_cross_species_v2.py`), and the two
consistency checks that re-derive headline counts from the stored tables
(`verify_numbers.py`, `verify_fig2d_fig8.py`). Paths resolve relative to the
archive for the tier-1 scripts, so these run after extraction without editing,
provided the Python dependencies in `requirements.txt` are installed. The
`code/primary_v2/` scripts were written for the working tree and carry absolute
`BASE` paths; set those to the extracted directory before running them.

**Tier 2 — additionally needs raw or external data.** These read files that are
not redistributed here and must be obtained first:

| Script | Extra input |
| --- | --- |
| `m3_ivf_vs_pa.py` | GSE164812 gene-level FPKM matrix — place at `data/raw/GSE164812/GSE164812_gene_FPKM_matrix.txt.gz`; regenerates `processed/m3_ivf_vs_pa_results.csv` (6,860 genes) |
| `m16c_embryo_pseudobulk_deseq2_v3.py` | salmon quantification (`salmon_out/`), Sscrofa11.1 GTF, GSE164812 FPKM matrix |
| `m16d_nbglm_embryo_sensitivity_v3.py` | same as above |
| `m16_factor_go_enrichment_v3.py` | NCBI `gene2go.gz` (1.3 GB, all species) — place under `data/external/` |
| `m22_ortholog_crossspecies_v3.py` | NCBI gene_info / ortholog tables under `data/external/` |
| `m24_p1_stability_v3.py` | retrains MOFA+ (needs `mofapy2`); the archived stability tables make this optional |
| `m2_*`, `m7_*`, `m10_*`, `m11_*`, `sra_*` | raw reads / CGmap files under `data/raw/`, plus salmon, sratoolkit and pySCENIC |

For the Tier 2 scripts, download the raw data listed under *Data availability*
into `data/raw/` and adjust the path variables at the top of each script
(`BASE`, `ROOT`, `OUT`) to your environment. `code/cgmap_to_gene_v2.py` uses
`CG_DIR`, `GTF`, `OUT`; `code/run_pipeline.sh` uses `BIN`, `SRADIR`, `TMP`,
`LOGDIR`, `OUTDIR`. Three scripts also accept an environment variable instead
of editing: `MZT_ROOT` (project root) for
`m16d_nbglm_embryo_sensitivity_v3.py` and `m22_ortholog_crossspecies_v3.py`,
and `MZT_GTF` (gunzipped *Sus scrofa* GTF) for `cpg_depth_wsl.py`.

The v3 scripts that ship with a `_arch_base()` resolver at the top return the
original hard-coded path whenever it exists and otherwise map it onto the
extracted archive, so they behave identically on the original working tree and
on a fresh extraction.

**One script is a producer, not a consumer.** `m13b_mofa_v3_fixed.py` refits
the MOFA+ model and overwrites `mofa_multiomics_model_v3.hdf5` together with
the factor, weight and variance tables derived from it. The fit is seeded
(`seed=42`) but not bit-reproducible across machines, BLAS builds or `mofapy2`
versions: a refit here reproduced the weight vectors at r > 0.999 and recovered
42–43 of the 44 genes in each gene set, changed 1–2 members per set, and moved
the perturbation P values by up to 0.12. The tables in this archive are the run
the manuscript reports. Everything downstream of the fitted model is
deterministic; if you refit, restore the shipped tables before running anything
else.

### Column semantics in `processed/m3_ivf_vs_pa_results.csv`

The `significant` column holds one of three **strings** — `NS`,
`Up (PA>IVF)`, `Down (PA<IVF)` — and is *not* a boolean flag. Because `"NS"` is
a non-empty string, `df['significant'] == True` evaluates to `False` on every
row while `df['significant'].astype(bool)` evaluates to `True` on every row;
either reading silently misreports the result. Use the boolean `is_significant`
column, the short `direction` column (`Up` / `Down` / `NS`), or test
`significant != 'NS'`. The table contains 6,741 NS, 104 down and 15 up genes out
of 6,860 tested; 198 genes reach `padj < 0.05`, of which 119 also exceed
|log2FC| > 1.

## Scripts (`code/`)

The `code/` directory contains the full analysis pipeline (178 Python scripts
plus the shell drivers), organized by analysis module. The 15 scripts under
`code/primary_v2/` are the ones that produce the manuscript's numbers; everything
else is either upstream preprocessing, a figure builder, or a check. The main
modules are:

| Module | Purpose |
| --- | --- |
| `m2_*.py` | Data integration — Harmony batch correction and atlas projection |
| `m3_*.py` | PA/IVF bulk RNA-seq differential expression and validation |
| `m4_*.py` | MOFA+ multi-omics integration and promoter CpG analysis |
| `m5_*.py` | Developmental trajectory and Waddington optimal transport |
| `m6_*.py` | Transcriptome-based metabolic scoring |
| `m7_*.py` / `m9_*.py` | Gene-regulatory network (SCENIC) and TF/lineage analysis |
| `m8_*.py` | RNA-only MOFA+ robustness analysis |
| `m10_*.py` / `m11_*.py` | CGmap processing and CGmap-to-MOFA integration |
| `m12–m16` | Methylation matrix, R², MOFA+ comparison, DESeq2, GO enrichment |
| `m19_*.py` | In-silico regulon perturbation |
| `m20_*.py` | SHAP donor classifier |
| `m21–m24` | Cross-species, trajectory, PA validation, F1 stability |
| `regenerate_*.py` | Final publication-figure regeneration |
| `*.sh` | SRA→fastq→salmon batch quantification (WSL2) |

> **v3 scripts:** `m11_cgmap_to_mofa_v3.py`, `m13b_mofa_v3_fixed.py`,
> `m16_factor_go_enrichment_v3.py`, `m16c_embryo_pseudobulk_deseq2_v3.py`,
> `m16d_nbglm_embryo_sensitivity_v3.py`, `m19_silico_perturbation_v3.py`,
> `m22_ortholog_crossspecies_v3.py`, `m24_p1_stability_v3.py`,
> `m25_v3_factor_dynamics.py`, `m25b_v3_factor_dynamics_pseudobulk.py`,
> `m25c_v3_lofo_bootstrap.py`, `verify_table2_geneset_perm_v3.py`,
> `donor_aware_analysis_v3.py`, `cpg_v3_recompute.py`, `regen_tables_v3.py`,
> `reviewer_fix_perturb_perm_v3.py`, `sra_salmon_pipeline_v3.py`,
> `m26_projection_expr_matched_null.py` (gene-identity null for the atlas
> projections), `make_embryo_level_summary.py` (re-derives the embryo-level
> summary table including the BH column),
> `zga_tf_ivf_pa_v3.py` (see manuscript Methods for each script's role).
>
> Note: the MOFA+ training step for the primary model is
> `code/primary_v2/build_primary_model.py`; its outputs are in
> `processed/m4_mofa/primary_v2/` (`weights_RNA_primary.csv`,
> `weights_METH_primary.csv`, `factors_primary.csv`, `r2_primary.csv`, the two
> input views and the posterior arrays). The `_v3` and `_v2` fitted tables in the
> same directory belong to the earlier fits and are marked `current=false`.
> MOFA+ can be run with `mofapy2` (Python) or the `MOFA2` Bioconductor R package;
> the trained outputs are provided here so the downstream analyses are fully
> reproducible.

## License

MIT — see [LICENSE](LICENSE).

## How to cite

Liu S, Liu Z, Pei Y. (2026). Multi-omics profiling of porcine GV oocytes
identifies a candidate RNA-dominant module reduced in parthenogenetic embryos.
*Theriogenology* (under revision). [journal DOI pending].

Code archive: Zenodo, **concept DOI 10.5281/zenodo.22079172**
(https://doi.org/10.5281/zenodo.22079172), which always resolves to the latest
released version — currently **3.0** (2026-12-14). Cite the concept DOI rather
than a version-specific DOI so that readers are taken to the current release.
