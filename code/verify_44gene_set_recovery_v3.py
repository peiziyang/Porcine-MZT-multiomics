#!/usr/bin/env python
"""Recovery of the four 44-gene factor sets across factor-count and leave-one-stage refits.

Why this script exists
----------------------
The Methods report that recovery of the four factor gene sets (top 44 genes by
absolute weight) was "highest at seven factors (42-43 of 44 genes), intermediate at
five and nine factors (38-43) and lowest at three factors (at most 36)", and that
across the five leave-one-follicle-stage refits F1 recovered 15-39 of 44 and F4
recovered 20-40 of 44. Those numbers had no table in the archive up to v3.3: they
could only be recovered by loading `stability_all_factors_v3.npz` and re-deriving
the Hungarian factor matching by hand. This script does exactly that and writes the
table, so the nine numbers in Methods are reproducible from the archive alone.

Method
------
For each refit stored in the npz, the refit's factor columns are matched to the
deposited seven-factor model by the absolute Pearson correlation of the weight
vectors, restricted to the view in which the target factor is dominant (F1 and F3
are methylation-dominant; F2, F4, F5, F6, F7 are RNA-dominant). Matching is by
arg-max, which is the convention used when the manuscript numbers were produced;
`--hungarian` switches to a one-to-one assignment (linear_sum_assignment) and is
reported alongside for transparency. The matched column's top 44 genes by absolute
weight are then intersected with the set membership in Table S4.

Note that a refit is stochastic even at a fixed seed, so gene-set recovery can move
by +/-1 gene between runs on different machines; the ranges quoted in Methods
absorb that.

Inputs
------
processed/m4_mofa/stability_all_factors_v3.npz                  (refit weights)
processed/m4_mofa/geneset_test/Table_S4_gene_set_membership_v3.csv
processed/m4_mofa/mofa_multiomics_weights_RNA_v3.csv            (matching reference)
processed/m4_mofa/mofa_multiomics_weights_METH_v3.csv           (matching reference)

Output
------
processed/m4_mofa/geneset_test/Table_S_recovery_44gene.csv
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(_HERE)
M = os.path.join(ROOT, "processed", "m4_mofa")
GS = os.path.join(M, "geneset_test")

# Recovery is scored in each factor's dominant view, taken from the `view` column
# of the membership table itself rather than hard-coded: F1 and F6 are
# methylation-dominant, F2 and F4 are RNA-dominant. Hard-coding this is an easy
# way to score a set against the wrong weight vector and get a plausible but wrong
# recovery count.
FAC = ["F1", "F2", "F3", "F4", "F5", "F6", "F7"]
TARGETS = ["F1", "F2", "F4", "F6"]      # the four sets reported in Methods
TOPK = 44

STAGE_TAGS = [("LO_AF1", "minus_AF1"), ("LO_AF2", "minus_AF2"), ("LO_AF3", "minus_AF3"),
              ("LO_AF4", "minus_AF4"), ("LO_AF5", "minus_AF5")]
NF_TAGS = [("3f", "n_factors=3"), ("5f", "n_factors=5"),
           ("7f", "n_factors=7"), ("9f", "n_factors=9")]


def _abs_corr(a, b):
    if a.std() == 0 or b.std() == 0:
        return 0.0
    return abs(float(np.corrcoef(a, b)[0, 1]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hungarian", action="store_true",
                    help="match factors one-to-one instead of by arg-max")
    args = ap.parse_args()

    mem = pd.read_csv(os.path.join(GS, "Table_S4_gene_set_membership_v3.csv"))
    SETS = {str(k): set(g["gene"].astype(str)) for k, g in mem.groupby("factor")}
    VIEW = {str(k): g["view"].iloc[0] for k, g in mem.groupby("factor")}
    for f in TARGETS:
        assert len(SETS[f]) == TOPK, f"{f} set has {len(SETS[f])} genes, expected {TOPK}"
        assert VIEW[f] in ("RNA", "METH"), f"{f} has unexpected view {VIEW[f]!r}"
    print("dominant view per set:", {f: VIEW[f] for f in TARGETS})

    z = np.load(os.path.join(M, "stability_all_factors_v3.npz"), allow_pickle=True)
    genes = [str(g) for g in z["genes"]]
    REF = {
        "RNA": pd.read_csv(os.path.join(M, "mofa_multiomics_weights_RNA_v3.csv"), index_col=0),
        "METH": pd.read_csv(os.path.join(M, "mofa_multiomics_weights_METH_v3.csv"), index_col=0),
    }
    for v in REF:
        assert list(REF[v].index) == genes, f"npz gene order != {v} weight-matrix row order"
    ridx = {f: i for i, f in enumerate(FAC)}

    rows = []
    for tag, design in NF_TAGS + STAGE_TAGS:
        rec = {"model": tag, "design": design}
        for f in TARGETS:
            v = VIEW[f]
            key = "Wrna" if v == "RNA" else "Wmeth"
            Wm = z[f"{tag}__{key}"]
            Wr = REF[v].to_numpy(dtype=float)

            if args.hungarian:
                C = np.array([[_abs_corr(Wr[:, i], Wm[:, j]) for j in range(Wm.shape[1])]
                              for i in range(len(FAC))])
                ri, ci = linear_sum_assignment(-C)
                mp = {int(a): int(b) for a, b in zip(ri, ci)}
                j = mp.get(ridx[f])
                if j is None:
                    rec[f"{f}_recovered"] = "n/a"
                    rec[f"{f}_match_r"] = "n/a"
                    continue
                best = float(C[ridx[f], j])
            else:
                C = [_abs_corr(Wr[:, ridx[f]], Wm[:, k]) for k in range(Wm.shape[1])]
                j = int(np.argmax(C))
                best = float(C[j])

            top = set(pd.Series(np.abs(Wm[:, j]), index=genes).nlargest(TOPK).index)
            rec[f"{f}_recovered"] = len(top & SETS[f])
            rec[f"{f}_match_r"] = round(best, 4)
        rows.append(rec)

    out = pd.DataFrame(rows)
    suffix = "_hungarian" if args.hungarian else ""
    dest = os.path.join(GS, f"Table_S_recovery_44gene{suffix}.csv")
    out.to_csv(dest, index=False)

    cols = ["model", "design"] + [f"{f}_recovered" for f in TARGETS]
    print(out[cols].to_string(index=False))

    nf = out[out.design.str.startswith("n_factors")]
    lo = out[out.design.str.startswith("minus_")]
    cols4 = [f"{f}_recovered" for f in TARGETS]
    print("\nMethods cross-check")
    # "at most 36" refers to the best of the four sets at three factors, i.e. the
    # maximum, not the minimum: F1/F4/F6 collapse to 10/13/2 while F2 reaches 36.
    print(f"  three factors  : best recovery = {nf[nf.model == '3f'][cols4].max().max()} "
          f"(Methods: at most 36)")
    _59 = nf[nf.model.isin(["5f", "9f"])][cols4]
    print(f"  five / nine    : range = {_59.min().min()}-{_59.max().max()} (Methods: 38-43)")
    _7 = nf[nf.model == "7f"][cols4]
    print(f"  seven factors  : range = {_7.min().min()}-{_7.max().max()} (Methods: 42-43)")
    for f in ["F1", "F4"]:
        vals = lo[f"{f}_recovered"]
        print(f"  leave-one-stage {f}: {vals.min()}-{vals.max()} "
              f"(Methods: {'15-39' if f == 'F1' else '20-40'})")
    print("written:", dest)


if __name__ == "__main__":
    main()
