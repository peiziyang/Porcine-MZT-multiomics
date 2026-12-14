# ADDENDUM v3.5 — regulon source tables, and the figure audit

**Release date:** 2026-12-11
**Base:** v3.4 (`Porcine-MZT-multiomics-v3.4.zip`, md5 `fc372cd7d5251b9d92a7ea7cccb53dd0`)
**Scope:** additive. **No analysis result changes.** Every file present in v3.4 is
byte-identical in v3.5.

---

## Why this release exists

The audit that produced v3.4 checked *text* numbers against *shipped tables*.
This release answers the next question a referee asks: can the figures be traced
to a file in the archive?

Three of them could not:

1. **Fig. 6A/B** — the regulon-activity matrix behind the stage-resolved
   landscape (`m7_regulon_activity.csv`) was produced by `code/m7_grn.py` but the
   table itself was never deposited, so panel A could not be redrawn or checked.
2. **Supp. Figs. S7/S8** — the AUCell matrix, the cell-to-stage map and the
   cisTarget regulon table behind the per-cell regulon panels were all absent.
3. **Fig. 4** — the perturbation drew its TF–target edges from
   `regulons_coexpr.csv`, which was also absent, so the 246 × 50 network the
   Methods describe could not be inspected.

All five tables are now shipped. Nothing was recomputed and no number moved.

The same audit, and the package gating that followed it, caught ten defects on the **figure** side. Figures live in
the submission package, not in this archive, but they are recorded in §4 because
they explain why the Methods paragraph on regulons was rewritten.

---

## 1. New files

| File | Content |
| --- | --- |
| `processed/m7_regulon_activity.csv` | 113 co-expression regulons × 9 stages (E0–E8); mean z-scored target expression per stage. Source of Fig. 6A/B |
| `processed/m7_cell_stage_map.csv` | 1,833 cells: `cell_id`, `dataset`, `stage_label`, `stage_order` (GV = −1, E0–E14, in vitro = 20, pgEpiSC = 30) |
| `processed/pyscenic_out/regulons_coexpr.csv` | 246 regulators × 50 co-expressed targets; the network used for the in silico perturbation (Fig. 4) |
| `processed/pyscenic_out/regulons_ctx.csv` | cisTarget enrichment output, 261 TF–motif rows covering 46 regulators; ten columns (`TF`, `MotifID`, `AUC`, `NES`, `MotifSimilarityQvalue`, `OrthologousIdentity`, `Annotation`, `Context`, `TargetGenes`, `RankAtMax`) |
| `processed/pyscenic_out/aucell_scores_full.csv` | 1,833 cells × 46 regulons, AUCell activity. Source of Supp. Figs. S7/S8 |

Sizes: 23 KB, 58 KB, 81 KB, 545 KB and 1.4 MB. Together they add ~2.1 MB
uncompressed.

`regulons_ctx.csv` is shipped with a single header row. pySCENIC writes its
`ctx.csv` with a three-row header (a grouping row, a field-name row and an index
row), which `pandas.read_csv` consumes as data: the frame then comes back with
263 rows and columns named `Unnamed: 0`, `Unnamed: 1`, `Enrichment`,
`Enrichment.1`, … and every field name is lost. The header was flattened onto one
row and the 261 data rows were copied through as text, so all 2,610 cells are
character-identical to the raw output; only the header layout differs.

---

## 2. Three regulon collections — why their top-15 lists differ

The archive now contains three different regulon collections, and a reader who
puts Fig. 6A next to Supp. Fig. S7 will notice that the two rankings barely
overlap. They are not meant to. The manuscript now says so explicitly.

| | Fig. 4 (perturbation) | Fig. 6A/B (landscape) | Supp. Figs. S7/S8 (AUCell) |
| --- | --- | --- | --- |
| Table | `regulons_coexpr.csv` | `m7_regulon_activity.csv` | `aucell_scores_full.csv` |
| Regulators | 246 | 113 | 46 |
| Targets per regulator | 50 | 100 | variable (cisTarget output) |
| How targets were defined | co-expression (pySCENIC GRN step) | \|Spearman ρ\| on the E0–E8 atlas | pySCENIC + cisTarget motif enrichment |
| Score | mean z-scored target expression | mean z-scored target expression | AUCell |
| Cell coverage | atlas cells | stage means, E0–E8 only | all 1,833 cells (GV, E0–E14, in vitro, pgEpiSC) |
| Ranked by | 8 key TFs chosen a priori | mean activity across E0–E8 | variance of per-cell AUC |

The 113-regulon table keeps only regulators with at least ten detected targets
out of a curated panel of 209 mammalian transcription factors and developmental
regulators; the 15 shown in Fig. 6A are those with the highest mean activity.
Supp. Figs. S7/S8 instead show the 15 and 10 regulons with the largest per-cell
variance across the full atlas, which is why E2F1, TET3, UHRF1 and FOXO1 top
Fig. 6A but not S7. Both rankings are correct for their own score; they are not
interchangeable, and the Methods now states that.

Reproducing the two panels from the shipped tables, in full, takes four lines:

```python
aucell = pd.read_csv('processed/pyscenic_out/aucell_scores_full.csv', index_col=0)
stage  = pd.read_csv('processed/m7_cell_stage_map.csv').set_index('cell_id')
top15  = aucell.var().sort_values(ascending=False).head(15).index      # Supp. Fig. S7
top15  = pd.read_csv('processed/m7_regulon_activity.csv', index_col=0) \
           .mean(axis=1).sort_values(ascending=False).head(15).index    # Fig. 6A
```

Both return the exact row order printed in the figures.

---

## 3. What the manuscript used to say, and what it says now

Methods previously read:

> Regulon inference used pySCENIC v0.12.1 co-expression networks (246 porcine
> regulators, 50 targets each) [21]. Per-cell regulator activity was estimated as
> mean z-scored target expression.

Two of those clauses were true of the perturbation only, and the same sentence
was being read as a description of Fig. 6. It is now split into three, one per
collection, and ends with the statement that the rankings are not interchangeable
(§2 table). The Fig. 6 legend likewise no longer attributes the panel to
"246 porcine regulators × 50 targets"; it reads "Top 15 of 113 co-expression
regulons … 100 most strongly co-expressed genes", and points to Supp. Figs. S7/S8
for the motif-informed version. The results subsection heading lost the word
"SCENIC" for the same reason.

Supp. Fig. S7 and S8 legends were one line each ("SCENIC regulon activity by
stage", "Regulon activity heatmap"). They now state the score (AUCell), the
selection rule (variance of per-cell AUC), the number of regulons retained (46)
and the cell coverage (1,833 cells).

---

## 4. Figure defects found in the same audit

These were fixed in the submission package; they are listed here for the record.

1. **Fig. 8A** carried the note "all NS" while the panel contains the
   genome-wide comparison, which is significant (P = 0.0022). The panel now
   names each of the four comparisons with its own P: genome-wide 0.0022,
   GV-expressed 0.837, expression/length-matched 0.262, density 0.945. The
   figure therefore now agrees with the sentence in its own legend — "the
   direction of the comparison depended on background choice".
2. **Fig. 6A** was titled "SCENIC regulon activity". The panel is the
   co-expression approximation, not the pySCENIC motif workflow, and is now
   titled "Co-expression regulons: top 15".
3. **Supp. Fig. S7** plotted its stages alphabetically, which put **GV after
   E14** — the earliest stage at the far right of a developmental time course.
   Both supplementary regulon panels are now ordered by `stage_order`
   (GV, E0–E14, in vitro, pgEpiSC).
4. **Supp. Fig. S8** drew raw AUCell values (0–0.5) on a −2…+2 colour scale,
   which compressed every cell into the band just above zero and printed an
   almost blank panel. Rows are now z-scored and the bar is labelled
   "AUCell (row z-score)", which is what the −2…+2 range had implied all along.
5. **Both supplementary regulon panels lost their 170 mm canvas** in the first
   rebuild pass and were re-cut before release. Drawn at `figsize=(10, 5.2)`
   inches and never narrowed, the SVG came out 706.3 × 360.8 pt, i.e.
   249.1 × 127.3 mm, while every other supplementary figure is 170 mm; the
   previous SVG had declared 170 mm, so this was a regression against the
   figure set, not an inherited flaw.
6. **The regenerated rasters were anisotropically resampled.** The 600-dpi
   render was 5,884 × 3,006 px (aspect 1.9574) and was then LANCZOS-squeezed
   into the shipped 4,016 × 2,089 box (aspect 1.9225): a 1.8 % horizontal
   squash in S7, and a 2.0 % stretch in S8 (5,457 × 3,198 → 4,016 × 2,306).
   Small enough to pass a glance, large enough to turn markers into ellipses
   and to condense the glyphs.

   Both are fixed by construction rather than by measurement tolerances: the
   tight bounding box is solved to 170.00 mm wide **and** to the aspect ratio of
   the shipped pixel box, and the rasters are then exported straight at 600 dpi
   — 4,016 px is 170 mm at 600 dpi — so nothing is resampled and the SVG and the
   rasters describe the same geometry. Verified on the shipped files: S7
   4,016 × 2,089 and S8 4,016 × 2,306 in all three formats (CMYK, 600 dpi, JPG
   q95 / TIFF LZW), SVG 481.7 × 250.7 pt and 481.7 × 276.7 pt = 169.9 mm wide,
   and no resize step anywhere between the render and the deposited file.
7. **Fig. 1 and Fig. 5 shipped two different artworks in one package.** The JPG
   and SVG were the 10:34 / 14:57 builds ("Follicle stage", "Donor", "F4
   gene-level log2FC (36/44)") and the TIFF was the 17:32 relabel
   ("Developmental stage", "Antral follicle stage", "embryo level"). Re-running
   the current builder reproduces the 17:32 SVG byte for byte, so those are the
   current ones and the JPG/SVG were stale; both figures were rebuilt and
   re-exported. Fig. 5's raster is now 4,487 × 4,478 px, one pixel narrower,
   which is where the current build's tight bounding box rounds.
8. **Supp. Figs. S1 and S2 in `figures_final_tiff` were the pre-correction
   renderings** — r = 0.733 and 0.812 against the pixels embedded in the
   supplementary .docx, which the upload folder matches at r = 1.0000. The
   corrected files were copied back.
9. **Fig. S3's SVG declared 209.32 × 214.22 mm** against 170 × 174 mm for its
   rasters and its docx extent. The artwork had been scaled up uniformly, so
   aspect and geometry were intact and only the declaration was wrong; it now
   reads 170 mm × 173.9664 mm, matching its viewBox aspect to six decimals.

10. **Four supplementary figures printed below 6 pt.** Supp. Fig. S1 had five
    labels at 5.35 pt, Supp. Fig. S3 thirty-four at 5.69 pt, Supp. Fig. S7
    fifteen legend entries at 4.60 pt plus twenty-three tick labels at 5.50 pt,
    and Supp. Fig. S8 twenty-seven tick labels at 5.50 pt. Vector and raster
    agreed in every case, so this was the submission's own typography rather
    than a conversion fault - but 5 pt type is not legible in print, and the
    rest of the set keeps a 6 pt floor. The causes differed, so the repairs do
    too: S1's box was shrunk whole because one line
    (`GSE234116 + GSE235729`) measures 26.8 mm in a 22.4 mm slot, and it is now
    split across two lines at 6.32 pt; S3 was drawn on a 9 in canvas and then
    resized to 4,016 px - a 0.813 linear shrink of every label - and is now
    drawn straight at the shipped pixel box with an explicit millimetre layout
    and no resize, so its ticks print at 7.0 pt; S7 and S8 were simply set at
    4.6/5.5 and now read 6.0/6.2. The whole set audits at 6.0 pt or above.

Items 5-10 share one root cause with 1-4: a conversion or sizing step that was
never checked against the artefact it was supposed to match - the 600-dpi
raster, the canvas it declares, or the 6 pt floor the set keeps. The submission
package now carries byte-identical copies of every figure across its three
formats and its two figure sets, and it has been audited label by label for type
size.

---

## 5. What was checked and did not change

- Every table and every number carried over from v3.4 unchanged; no analysis was
  re-run for this release.
- The 44-gene recovery, the cross-view correlations, the factor-number
  sensitivity, Table 1 and Table 2, and the atlas projection statistics are all
  as published in v3.4.
- Fig. 6A's regulon ordering is reproduced exactly by ranking
  `m7_regulon_activity.csv` on the mean across E0–E8 (15/15 identical, same
  order), and Supp. Fig. S7's ordering by ranking the AUCell variance (15/15
  identical, same order). Both checks were run against the files shipped here.
- The two supplementary regulon panels were re-cut at the correct 170 mm canvas
  and at the aspect ratio of their shipped pixel box, then exported directly at
  600 dpi so that no resampling sits between the render and the deposited file
  (§4 items 5–6). The embedded copies in the supplementary .docx keep the pixel
  sizes the layout expects (2,400 × 1,248 and 2,435 × 1,400), so no inline
  extent, paragraph or table moved; the PDF was re-exported from that .docx and
  its figures match the embedded copies at r ≥ 0.9997.
- The manuscript's gilt-per-stage sentence was corrected on the text side only:
  it said "AF2–AF5 each include three or four gilts", but Supplementary Table S3
  shows AF3 draws on two (gilts 201 and 803). Gilt identity was re-verified
  against the CGmap QC report for all 32 oocytes: zero inconsistencies, and the
  oocyte-number blocks map one-to-one onto gilts (11–15 → 201, 51–55 → 205,
  61–66 → 801, 82–86 → 803).

---

## 6. File changes relative to v3.4

| Status | Path |
| --- | --- |
| added | `processed/m7_regulon_activity.csv` |
| added | `processed/m7_cell_stage_map.csv` |
| added | `processed/pyscenic_out/regulons_coexpr.csv` |
| added | `processed/pyscenic_out/regulons_ctx.csv` |
| added | `processed/pyscenic_out/aucell_scores_full.csv` |
| added | `ADDENDUM_v3.5.md` |
| replaced | `README.md` (v3.5 entry in the version history) |
| replaced | `CITATION.cff` (version and date) |

Six files were added and two replaced; the remaining 302 entries are
byte-identical to v3.4 and none was deleted (304 → 310 entries).

`regulons_coexpr.csv` and `regulons_ctx.csv` are carried as evidence rather than
as inputs: nothing in the archive re-derives them, because both come out of a
pySCENIC run that needs the pig motif databases (500 MB, not distributable
here). They are included so that the 246 × 50 network and the 46 cisTarget
regulons can be inspected and matched against the manuscript, which is what the
audit found missing.
