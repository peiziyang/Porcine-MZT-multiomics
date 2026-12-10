# Addendum — v3.2

**Released:** 2026-12-10
**Supersedes:** v1.0 (10.5281/zenodo.22079173), v2.0 (10.5281/zenodo.22859097),
v3.0 (10.5281/zenodo.24830106), v3.1 (10.5281/zenodo.24930029)
**Concept DOI (always resolves to the latest version):** 10.5281/zenodo.22079172

## What changed relative to v3.1

This release corrects **one table family only**. No analysis conclusion, statistical result,
figure, or manuscript statement changes. Every other file in this archive is byte-identical
to v3.1.

### Corrected: the F1 stability tables now state which MOFA view they use

`processed/m4_mofa/p1_factor_sensitivity_v3.csv` and
`processed/m4_mofa/p1_lo_donor_stability_v3.csv` previously reported a single `f1_top10`
column with **no indication of the MOFA view** it came from. It was in fact the **RNA view**.

F1 is a methylation-dominant factor: 57.83% of variance in the methylation view versus
**0.0022%** in the RNA view (Supplementary Table S4). Its RNA weights are therefore of order
2e-4 — numerical noise. Ranking genes on that view returns ACTR3, ARHGAP21, RNF2 and similar
genes, which a reader would reasonably mistake for the F1 top genes. The actual F1 top ten
(Supplementary Table S6) are HABP2, SLC34A2, SPATS2L, SLC10A3, DAB2, MON1A, USP44, ZP3,
PCID2 and BPNT1.

Both tables now report **both views side by side** and carry three additional columns:

| Column | Meaning |
| --- | --- |
| `view` | `METH` or `RNA` — which view's F1 weights the row uses |
| `F1_model_column` | 1-based column index of F1 in that model, after Hungarian matching to the archived v3 weights |
| `F1_match_r` | Strength of that alignment; below 0.9 flags a model departing from the reference structure (3-factor model 0.82; leave-out AF5 0.55) |

The methylation-view rows reproduce the manuscript exactly: in the seven-factor model the F1
top ten are those listed above, of which only ZP3 belongs to the previously proposed five-gene
set — consistent with the Results and Discussion statements that this set is not carried
forward under the present decomposition.

> Note on recovery counts: these tables count recovery within the **top 10**, whereas the
> manuscript counts within the **top 44**. In the nine-factor model ZP3 ranks 12th, so the
> table shows 0/5 while the manuscript's top-44 count still includes it. The two are not in
> conflict; please cite the cutoff used.

### Root cause, recorded so it does not recur

`mofapy2` returns `W_list` with a **view order that flips between runs**. Both
`m24_p1_stability.py` (v2) and `m24_p1_stability_v3.py` (v3) contain the identical line
`W_list[1]  # RNA view is index 1`; the v2 run happened to receive the methylation matrix, the
v3 run the RNA matrix. **Never infer the view from a fixed index** — correlate `Z @ W.T`
against the standardised view matrices, or use the archived weight matrices directly
(`mofa_multiomics_weights_{METH,RNA}_v3.csv`).

`code/m24_p1_stability_v3.py` is retained with a warning header for provenance;
`code/m24b_p1_stability_dualview_v3.py` is the corrected analysis. It reads the archived
weights, so it does **not** require retraining MOFA+.

### Added

| File | Purpose |
| --- | --- |
| `processed/m4_mofa/STABILITY_TABLES_README.md` | How the three stability table families relate (v2 reference set vs v3 current) |
| `processed/m4_mofa/p1_stability_corrected_meta.json` | Machine-readable comparison against the v2 tables, with alignment diagnostics per model |
| `processed/m4_mofa/stability_all_factors_v3.npz` | Z / W for all eleven fitted models (3-, 5-, 7-, 9-factor and five leave-one-follicle-stage-out), so any derived metric can be recomputed offline |
| `code/m24b_p1_stability_dualview_v3.py` | Dual-view stability analysis; relative paths, no retraining required |

### Metadata repaired

`CITATION.cff` and `README.md` were still pointing at v3.0 in the v3.1 archive. In v3.2:

- `CITATION.cff`: the `identifiers:` block was malformed in every release to date
  (`identifiers:/n` — a literal slash-n instead of a line break), which prevents GitHub from
  rendering the citation widget. The block is now valid YAML and points at the **concept DOI**,
  so it does not need to be edited on each release. `version` and `date-released` are updated.
- `README.md`: the version history now lists v3.1 and v3.2, and "How to cite" recommends the
  concept DOI rather than a version-specific DOI.

## Unchanged

The v2 tables `p1_factor_sensitivity.csv` and `p1_lo_donor_stability.csv` are **untouched** —
they are the source of Supplementary Table S5 and were already correct. The MOFA+ input
matrices, all figure-generating code, and all other processed results are byte-identical to
v3.1.
