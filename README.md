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

## Version 3.3 (v3 reanalysis)

This release (v3.3) accompanies the revised manuscript and reflects the **v3
variance decomposition** of the MOFA+ model. Under v3, factor semantics are:

| Factor | v3 view | Share | Note |
| --- | --- | --- | --- |
| F1 | methylation | 57.8% | leading methylation factor; RNA share 0.002% |
| F2 | RNA | 38.8% | leading RNA factor |
| F4 | RNA | 11.1% | stage-increasing program reduced in PA embryos |
| F6 | methylation | — | secondary methylation factor |

Files following the v2 factor semantics are retained under their `_v2` names as
**historical comparison only** and are superseded; the earlier five-gene set
(DNMT1, ZP3, ZP4, GDF9, RARRES1) is retained only as a post hoc historical
comparison. All v3 results use files suffixed `_v3` (e.g.
`processed/m4_mofa/mofa_multiomics_factors_v3.csv`,
`processed/m4_mofa/geneset_test/gene_set_permutation_results_v3.csv`,
`processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/bootstrap_ci_summary_nbglm_v3.csv`,
`processed/zga_tf_ivf_pa_v3/zga_tf_ivf_pa_all_tests_v3.csv`).

**Version history:**
- **v1.0** (2026-08-24) — initial archive.
- **v2.0** (2026-09-20) — original submission analysis.
- **v3.0** (2026-12-04) — v3 variance decomposition, embryo-level NB-GLM,
  formal-orthology cross-species permutation, single-ZGA-TF comparison, atlas
  revised to 1,910 cells with GSE164812 removed to keep SRP301735 independent.
- **v3.1** (2026-12-07) — added the MOFA+ input matrices, the genome-wide
  promoter-CpG Mann–Whitney test, and the stage-matched displacement and
  Waddington-OT sensitivity outputs.
- **v3.2** (2026-12-10) — corrects the F1 stability tables so each
  row states which MOFA view (methylation or RNA) its weights came from, and
  adds the archived factor weights of all eleven fitted models
  (`stability_all_factors_v3.npz`) so derived metrics can be recomputed without
  retraining. No analysis conclusion changed; all other files are byte-identical
  to v3.1. See `ADDENDUM_v3.2.md`.
- **v3.3** (2026-12-10, **current**) — adds a **gene-identity null** for the
  atlas projections (the 44 leading weights of each factor are reassigned to
  expression-matched surrogate genes with all other weights held fixed,
  10,000 permutations, seed 42) and a traceable embryo-level summary table that
  makes the Benjamini–Hochberg column reproducible. Ships the trimmed input
  submatrix `processed/m26_atlas_expr_E0E10_weighted.csv` (829 E0–E10 cells ×
  2,552 weighted genes) and resolves script paths relative to the archive, so
  both new scripts run unedited after extraction. No existing result file
  changed. See `ADDENDUM_v3.3.md`.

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
├── code/            # analysis scripts (Python + bash)
├── processed/       # intermediate / processed result tables (CSV, TXT)
├── requirements.txt # Python dependencies
├── LICENSE          # MIT
├── CITATION.cff     # citation metadata (Zenodo)
└── README.md        # this file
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
`processed/` and reproduce the numbers reported in the manuscript: the four
gene-set permutation tests (`verify_table2_geneset_perm_v3.py`), the
embryo-level summary and its BH column (`make_embryo_level_summary.py`), the
atlas projections and their gene-identity null
(`m26_projection_expr_matched_null.py`), the factor dynamics and stability
metrics (`m25c_v3_lofo_bootstrap.py`), the genome-wide promoter-CpG test
(`cpg_genomewide_mwu_v3.py`), the stage-matched displacement and OT sensitivity
(`m5b_stage_matched_displacement.py`,
`m5_wot_sensitivity_no_gse164812.py`), and the two consistency checks that
re-derive the headline counts from the stored tables (`verify_numbers.py`,
`verify_fig2d_fig8.py`). Paths resolve relative to the archive, so these run
after extraction without editing, provided the Python dependencies in
`requirements.txt` are installed.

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

The `code/` directory contains the full analysis pipeline (145 v1/v2 scripts
plus the v3 reanalysis scripts listed below),
organized by analysis module. The main modules are:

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
> Note: the MOFA+ factor training step produces the tables in `processed/`
> (e.g. `m4_mofa/mofa_multiomics_factors_v2.csv`,
> `m4_mofa/mofa_multiomics_weights_RNA_v2.csv`). MOFA+ can be run with
> `mofapy2` (Python) or the `MOFA2` Bioconductor R package; the trained outputs
> are provided here so the downstream analyses are fully reproducible.

## License

MIT — see [LICENSE](LICENSE).

## How to cite

Liu S, Liu Z, Pei Y. (2026). Multi-omics profiling of porcine GV oocytes
identifies a candidate RNA-dominant module reduced in parthenogenetic embryos.
*Theriogenology* (under revision). [journal DOI pending].

Code archive: Zenodo, **concept DOI 10.5281/zenodo.22079172**
(https://doi.org/10.5281/zenodo.22079172), which always resolves to the latest
released version — currently **v3.3** (2026-12-10). Cite the concept DOI rather
than a version-specific DOI so that readers are taken to the current release.
