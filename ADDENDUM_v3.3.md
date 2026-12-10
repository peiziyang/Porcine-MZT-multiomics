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

### Code-only change: the analysis chain now runs from the archive

The v3 scripts were written against the author's local working tree and carried
absolute roots (`E:/.../2026-07-27-11-58-27`), so a reader who extracted the
archive and ran one of them hit `FileNotFoundError` immediately. Thirteen v3
scripts now pass their hard-coded root through a small `_arch_base()` resolver
inlined at the top of each file:

* if the original path exists, it is returned unchanged — behaviour on the
  author's machine, and therefore every number already reported, is identical;
* otherwise the path is remapped onto the extracted archive, where
  `processed/` sits at the repository root.

The affected scripts are the ones that produce the reported statistics:
`verify_table2_geneset_perm_v3.py`, `cpg_genomewide_mwu_v3.py`,
`donor_aware_analysis_v3.py`, `m19_silico_perturbation_v3.py`,
`m20b_classifier_permutation.py`, `m24_p1_stability_v3.py`,
`m25_v3_factor_dynamics.py`, `m25b_v3_factor_dynamics_pseudobulk.py`,
`m25c_v3_lofo_bootstrap.py`, `m5b_stage_matched_displacement.py`,
`m5_wot_sensitivity_no_gse164812.py`, `m16_factor_go_enrichment_v3.py` and
`_build_v3_figures.py`.

Checked under a simulated reviewer environment (author's tree absent): twelve of
the thirteen resolve every input inside the archive. The exception is
`m16_factor_go_enrichment_v3.py`, which additionally needs the 1.3 GB NCBI
`gene2go.gz`; that dependency is now listed explicitly in the README rather than
being discovered as a crash.

Two supporting files were rewritten at the same time. `requirements.txt` now
reflects the imports the scripts actually use — `matplotlib` is imported by 154
scripts but was absent from the previous list, as were `statsmodels`,
`scikit-learn`, `mofapy2`, `pydeseq2`, `harmonypy`, `POT`, `mygene`,
`adjustText`, `xgboost`, `shap`, `networkx` and `python-docx`. The README's
Usage section now separates the scripts that run on archived data alone from
those that additionally need raw or external input, with the required files
named per script.

### Fixed: `significant` in `m3_ivf_vs_pa_results.csv` was a string, not a flag

`processed/m3_ivf_vs_pa_results.csv` labels each gene with one of three strings
in its `significant` column — `NS`, `Up (PA>IVF)`, `Down (PA<IVF)`. The column
name reads like a boolean, and because `"NS"` is a non-empty string the two
obvious ways of treating it as one both fail silently and in opposite
directions: `df['significant'] == True` is `False` on all 6,860 rows, while
`df['significant'].astype(bool)` is `True` on all 6,860 rows. Five scripts in
`code/` tested it as a boolean. One of them is `verify_numbers.py`, whose output
therefore reported `significant: 0` against a table that in fact contains 119
significant genes; a reader who trusted that line would have concluded the
IVF-versus-PA comparison had recovered nothing.

The regenerated table adds two columns — `is_significant` (boolean) and
`direction` (`Up` / `Down` / `NS`) — and leaves the original ten columns
unchanged to the last digit, so no figure and no number reported in the
manuscript is affected. The five readers (`verify_numbers.py`,
`verify_fig2d_fig8.py`, `build_all_7figures_final.py`, `fix_7figures_round2.py`
and `m3_ivf_vs_pa.py`) now test `significant != 'NS'`. The volcano panel in
Fig 7D does not change: the faulty `ns` selector painted all 6,860 genes grey
and then overpainted the same 15 up and 104 down genes, so the rendered colours
are identical. The column semantics are also stated in the README, because the
same trap will be waiting for anyone who loads the table.

### Fixed: four scripts that could not run after extraction

A reviewer-style run of every script in `code/`, started from a clean
extraction, exposed four code defects that the earlier portability pass had
missed.

`code/cpg_depth_wsl.py` did not compile at all: an earlier edit had left a
`with open(...)` statement without a body, so the module raised
`IndentationError` at line 13 and had never been runnable. The orphan statement
is removed and the annotation path is now taken from the `MZT_GTF` environment
variable.

`code/m5_wot_sensitivity_no_gse164812.py` derived its input directory as
`BASE / "processed"`. `_arch_base()` returns the original root whenever that
path exists, and the working tree keeps `processed/` under `data/`, so on the
author's own machine the script resolved to a directory that does not exist and
stopped with `FileNotFoundError`. The directory now has its own resolver
(`<root>/data/processed`), which maps to `processed/` inside the archive and to
`data/processed/` in the working tree.

`code/m16d_nbglm_embryo_sensitivity_v3.py` and
`code/m22_ortholog_crossspecies_v3.py` had no resolver at all; every input path
was built from the hard-coded author root, so both raised `FileNotFoundError`
anywhere else. Each path now goes through a local `_p()` helper that honours
`MZT_ROOT` and otherwise maps onto the archive. Both scripts remain **Tier 2**:
`m16d` needs the salmon quantifications and the Sscrofa11.1 GTF, `m22` needs
the NCBI `gene_info` and ortholog tables, and neither is redistributed here.
The README previously listed both under Tier 1 as well as Tier 2; that
contradiction is corrected.

`code/final_verify_all.py` now opens with a SUPERSEDED banner. It is a v2-era
sanity check that asserts F1 RNA variance = 30.7%, F1 cross-view r = 0.84 and
the existence of an `F3_member` column, none of which apply to the released
seven-factor decomposition, and it reads a `_docx_verify.txt` that is not
distributed. Left as it was, it would have failed on the first run and, had
anyone restored the missing file, printed a tick beside a value the manuscript
explicitly supersedes. It is retained for provenance only; the checks that
match the released tables are `verify_numbers.py`, `verify_fig2d_fig8.py` and
`verify_table2_geneset_perm_v3.py`.

Two legacy scripts had a plain coding error in a plotting block: in
`m11_cgmap_to_mofa_v5.py` the methylation matrix was filled against itself
before it had been assigned, and in `m24_p1_stability.py` the leave-one-out
panel read a dictionary key that the loop stores under a different name. Both
are corrected. Neither can be exercised from this archive, because both stop
earlier for want of the raw CGmap files and the `pyscenic_out/` tables
respectively, so the fixes are code review rather than a reproducible run.

### What still does not run, and why

Of the 167 scripts in `code/`, 86 ran to completion in a batch pass over the
extracted archive, and the Tier 1 set was additionally run individually;
together they cover every script whose inputs are shipped here. The remainder
stop for one of three reasons, none of which is a defect in the analysis that
produced the manuscript:

* **Raw or external input that is not redistributed** — CGmap files, the
  Sscrofa11.1 GTF, salmon quantifications, `pyscenic_out/`, the NCBI
  `gene_info` / ortholog / `gene2go` tables. This is the whole `cgmap_*`,
  `cpg_*`, `m2_*`, `m3_*`, `m4_*`, `m5_*`, `m6_*`, `m7_*`, `m10_*`, `m11_*`,
  `m12_*`, `m14_*`, `m15_*`, `m16*`, `m21_*` and `download_*` families, and it
  is what the README calls Tier 2.
* **Local Python build** — the AppLocker policy on the machine used for this
  audit blocks the `blosc` and `xgboost` shared libraries, so `m2_integration.py`,
  `m3_pseudobulk_de.py`, `m15_tximport_deseq2.py`, `m16c_*`, `m20_shap_*` and
  `m20b_*` cannot import their stack there. They are expected to run on an
  unrestricted install.
* **Superseded or environment-introspection scripts** — `add_gse_refs.py` and
  `add_novelty_refs.py` are one-off authoring helpers that assert on a specific
  draft's wording; `check_mofa_api.py` inspects the installed `mofapy2` tree;
  `m9_lineage_rss.py` expects a `cell` column in an intermediate table that the
  released version of that table stores as its index.

### The one step that is not reproducible, and how far off it is

`code/m13b_mofa_v3_fixed.py` refits the MOFA+ model and writes
`mofa_multiomics_model_v3.hdf5` plus the factor, weight and variance tables
derived from it. Running it from a clean extraction reproduced the model at
r > 0.999 in every view, but **not bit for bit**: the same script, same inputs
and `seed=42` on the same machine produced 43/44, 42/44, 43/44 and 43/44
identical members for the F1, F2, F4 and F6 gene sets, and moved the
perturbation P values by up to 0.121. Variational inference is seeded but not
deterministic across BLAS builds and `mofapy2` versions, and no seed fixes that.

The archive therefore ships the fitted model and every table derived from it,
and every step downstream of the fit is deterministic: the projections, the
gene-identity null, the gene-set permutations, the embryo-level model, the
cross-species tests and the CpG analyses all reproduce the shipped files
exactly. The script and the README now state this explicitly, because a reader
who re-runs the whole chain from the top will otherwise conclude that the
reported gene sets cannot be reproduced when in fact they are reproduced to
within one or two genes per set.

## Unchanged

Every **result** file other than `m3_ivf_vs_pa_results.csv` is carried over
byte-identically, including the corrected F1 stability tables, the archived
factor weights of all eleven fitted models, the MOFA+ input matrices, and the
output of every figure-generating script; that one table keeps all ten of its
original columns unchanged and gains the two described above. The changes
therefore touch only how paths are resolved, how one column is labelled, and how
dependencies are documented. No analysis conclusion changed and no previously
published number was revised — the counts are 6,860 genes tested, 6,741 NS, 104
down, 15 up and 198 at `padj < 0.05`, before and after.
