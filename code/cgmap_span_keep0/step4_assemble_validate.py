#!/usr/bin/env python
"""STEP 4 - assemble the gene x sample matrices and PROVE the reimplementation.

Three matrices come out of the same aggregation:

  span_keep0_A / _B   true zeros kept, NaN only where the interval has no CpG
  span_drop0_A / _B   zeros -> NaN -> gene median  (the published bug)

Validation is the whole point of this step: if `span_drop0_*` reproduces the
published `methylation_matrix.csv` to machine precision, then `span_keep0_*`
differs from the published matrix **only** in the intended respect (zeros kept
instead of imputed), and the F1 instability can be attributed with confidence.
The interval convention (A: start<=pos<=end, B: start<pos<=end) is chosen on the
same evidence and printed.

Outputs in out/
  methylation_span_keep0.csv      chosen-convention matrix (genes x samples)
  methylation_span_drop0.csv      same, zeros median-imputed (published rule)
  validate_vs_published.csv       per-comparison metrics
  validate_report.txt             human-readable verdict
  convention.json                 A or B, with the evidence
"""
import csv
import glob
import gzip
import json
import os

import numpy as np
import pandas as pd

import config as C


def load_span(cell):
    p = os.path.join(C.OUT, "span", f"{cell}.csv")
    if not os.path.exists(p):
        return None
    return pd.read_csv(p, index_col="gene_id")


def check_genespan_version():
    """Refuse to validate against the old off-by-one gene table.

    v1 wrote GTF start/end verbatim (1-based), so the interval became
    [start, end] while bedtools actually evaluates [start-1, end-1].
    v2 shifts both ends down by one.  ALDH1A1 is used as the marker.
    """
    with gzip.open(C.GENESPAN, "rt") as f:
        for line in f:
            q = line.split("\t")
            if len(q) >= 4 and q[3] == "ENSSSCG00000028996":      # ALDH1A1
                s = int(q[1])
                if s == 226161298:
                    print("[step4] genespan: v2 OK  ([start-1, end-1], matches bedtools)")
                    return
                raise SystemExit(
                    f"[step4] FATAL: genespan is the OLD off-by-one build "
                    f"(ALDH1A1 start={s}, expected 226161298).\n"
                    f"         Copy the v2 data/genespan.bed.gz from the PATCH before running.")
    print("[step4] genespan: marker gene not found, version unverified -- continuing")


def main():
    check_genespan_version()
    with open(C.SAMPLES) as f:
        samples = [r["cell"] for r in csv.DictReader(f)]
    pub = pd.read_csv(C.METH_MATRIX_PUB, index_col=0)          # samples x genes
    print(f"[step4] published matrix {pub.shape[0]} samples x {pub.shape[1]} genes")

    tables = {}
    for c in samples:
        t = load_span(c)
        if t is not None:
            tables[c] = t
    got = [c for c in samples if c in tables]
    print(f"[step4] span tables found for {len(got)}/{len(samples)} samples")

    frames = {}
    for conv, col in (("A", "mean_A"), ("B", "mean_B")):
        m = pd.DataFrame({c: tables[c][col] for c in got})
        frames[conv] = m
        nz = int((m.values == 0).sum())
        print(f"[step4] convention {conv}: {m.shape[0]:,} genes x {m.shape[1]} samples, "
              f"exact zeros {nz:,}, missing {int(m.isna().sum().sum()):,}")

    rows = []
    mats = {}
    for conv in ("A", "B"):
        keep = frames[conv]
        drop = keep.copy()
        drop = drop.mask(drop == 0)
        # PUBLISHED RULE: per-GENE median across samples.
        # `drop` here is genes x samples, so the median must run along axis=1.
        # (The original m12 script worked on a samples x genes frame and used the
        # default axis=0, which is the same thing. Using axis=0 on this frame would
        # give per-SAMPLE medians and is wrong -- that was the v1 bug.)
        med = drop.median(axis=1)
        drop = drop.T.fillna(med).T
        mats[conv] = (keep, drop)

        shared_g = [g for g in pub.columns if g in drop.index]
        shared_s = [s for s in pub.index if s in drop.columns]
        P = pub.loc[shared_s, shared_g]
        D = drop.loc[shared_g, shared_s].T
        K = keep.loc[shared_g, shared_s].T

        both = P.notna() & D.notna()
        pos = both & (P > 0)
        d_pos = (D.values - P.values)[pos.values]
        rows.append({
            "convention": conv,
            "shared_genes": len(shared_g),
            "shared_samples": len(shared_s),
            "n_both": int(both.values.sum()),
            "n_published_positive": int(pos.values.sum()),
            "max_abs_diff_positive": float(np.abs(d_pos).max()) if d_pos.size else np.nan,
            "mean_abs_diff_positive": float(np.abs(d_pos).mean()) if d_pos.size else np.nan,
            "frac_abs_diff_lt_1e6_positive": float((np.abs(d_pos) < 1e-6).mean()) if d_pos.size else np.nan,
            "pearson_positive": float(np.corrcoef(
                P.values[pos.values], D.values[pos.values])[0, 1]) if d_pos.size > 2 else np.nan,
            "published_pos_but_we_missing": int(((P > 0) & D.isna()).values.sum()),
            "we_positive_but_published_missing": int(((K > 0) & P.isna()).values.sum()),
            "n_true_zero_replaced_by_median": int(((K == 0) & (P > 0)).values.sum()),
        })
        print(f"[step4]   vs published ({conv}): max|d|={rows[-1]['max_abs_diff_positive']:.3e} "
              f"on {rows[-1]['n_published_positive']:,} positive entries, "
              f"r={rows[-1]['pearson_positive']:.6f}")

    val = pd.DataFrame(rows)
    val.to_csv(os.path.join(C.OUT, "validate_vs_published.csv"), index=False)

    best = val.sort_values("max_abs_diff_positive").iloc[0]
    conv = str(best["convention"])
    keep, drop = mats[conv]
    keep.to_csv(os.path.join(C.OUT, "methylation_span_keep0.csv"))
    drop.to_csv(os.path.join(C.OUT, "methylation_span_drop0.csv"))
    with open(os.path.join(C.OUT, "convention.json"), "w") as f:
        json.dump({"convention": conv,
                   "rule": "A: start<=pos<=end" if conv == "A" else "B: start<pos<=end",
                   "max_abs_diff_vs_published_positive":
                       float(best["max_abs_diff_positive"])}, f, indent=2)

    ok = float(best["max_abs_diff_positive"]) < 1e-6
    lines = []
    lines.append("CGmap -> gene span recompute: validation against the published matrix")
    lines.append("=" * 78)
    lines.append(val.to_string(index=False))
    lines.append("")
    if ok:
        lines.append(f"VERDICT: PASS. Convention {conv} reproduces the published "
                     f"gene-level METH values exactly")
        lines.append(f"         (max |difference| = {best['max_abs_diff_positive']:.2e} over "
                     f"{int(best['n_published_positive']):,} positive entries).")
        lines.append("         Therefore methylation_span_keep0.csv differs from the published")
        lines.append("         matrix ONLY in zero handling, as intended.")
    else:
        lines.append(f"VERDICT: NOT EXACT. Best convention {conv} still deviates by "
                     f"{best['max_abs_diff_positive']:.2e}.")
        lines.append("         Do NOT use the keep0 matrix until this is explained; send this")
        lines.append("         report back before any manuscript number is changed.")

    z = keep.values
    lines.append("")
    lines.append(f"keep0 matrix: {keep.shape[0]:,} genes x {keep.shape[1]} samples")
    lines.append(f"  exact zeros      : {(z == 0).sum():,} ({(z == 0).mean() * 100:.2f} %)")
    lines.append(f"  missing (no CpG) : {np.isnan(z).sum():,} ({np.isnan(z).mean() * 100:.2f} %)")
    lines.append(f"  mean level       : {np.nanmean(z):.4f}   max {np.nanmax(z):.4f}")
    nzr = int(best["n_true_zero_replaced_by_median"])
    lines.append(f"  entries where the published rule swapped a true 0 for the gene")
    lines.append(f"  median (i.e. how many values the old pipeline biased upward): {nzr:,}")
    lines.append(f"  of {int(best['n_both']):,} comparable entries ({nzr / max(int(best['n_both']), 1) * 100:.2f} %)")
    txt = "\n".join(lines)
    with open(os.path.join(C.OUT, "validate_report.txt"), "w") as f:
        f.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
