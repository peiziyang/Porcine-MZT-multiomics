#!/usr/bin/env python
"""Verify that the stored S14 table and the submitted Supplementary Table S14 agree cell by cell.

Reads   : data/processed/m4_mofa/Table_S14_sensitivity_v3.csv
          submission/_upload_REV23_20261210/04_Supplementary_Figures_and_Tables.docx
Writes  : nothing (exit code 0 = all cells match, 1 = mismatch)

Table S14 has 7 factors x 2 views = 14 data rows, two value columns:
  published          -> "%.2f"
  sensitivity refits -> "%.2f (true zeros kept); %.2f (ln CPM+1)"
Both value columns are checked, i.e. 28 strings.
"""
import html
import re
import sys
import zipfile

import pandas as pd

CSV = "E:/Workbuddy/2026-07-27-11-58-27/data/processed/m4_mofa/Table_S14_sensitivity_v3.csv"
DOCX = ("E:/一审返修-小布-第一篇文章/投稿材料/submission/_upload_REV23_20261210/"
        "04_Supplementary_Figures_and_Tables.docx")

VIEW_LABEL = {
    "RNA-view variance explained (%)": "RNA",
    "Methylation-view variance explained (%)": "METH",
}


def docx_table(path, index=18):
    x = zipfile.ZipFile(path).read("word/document.xml").decode("utf8")
    tbls = re.findall(r"<(?:\w+:)?tbl(?:\s[^>]*)?>.*?</(?:\w+:)?tbl>", x, re.S)
    tb = tbls[index]
    out = []
    for r in re.findall(r"<(?:\w+:)?tr(?:\s[^>]*)?>.*?</(?:\w+:)?tr>", tb, re.S):
        cells = re.findall(r"<(?:\w+:)?tc(?:\s[^>]*)?>.*?</(?:\w+:)?tc>", r, re.S)
        vals = [html.unescape("".join(re.findall(r"<(?:\w+:)?t(?:\s[^>]*)?>(.*?)</(?:\w+:)?t>", c, re.S)))
                for c in cells]
        out.append([v.strip() for v in vals])
    return out


def main():
    t = pd.read_csv(CSV).set_index("factor")
    rows = docx_table(DOCX)
    assert rows[0][0].startswith("Factor"), rows[0]

    # walk the docx rows, carrying the factor label down the merged cells
    doc = {}
    fac = None
    for r in rows[1:]:
        if r[0]:
            fac = r[0]
        doc[(fac, VIEW_LABEL[r[1]])] = (r[2], r[3])

    fails = []
    checked = 0
    for (fac, view), (pub_s, sens_s) in sorted(doc.items()):
        row = t.loc[fac]
        exp_pub = f"{row[f'r2_{view}_published']:.2f}"
        exp_sens = (f"{row[f'r2_{view}_truezeros']:.2f} (true zeros kept); "
                    f"{row[f'r2_{view}_lnCPM']:.2f} (ln CPM+1)")
        for label, got, exp in (("published", pub_s, exp_pub), ("refits", sens_s, exp_sens)):
            checked += 1
            ok = got == exp
            print(f"{'PASS' if ok else 'FAIL'}  {fac:<3} {view:<4} {label:<9} docx={got!r}  csv={exp!r}")
            if not ok:
                fails.append((fac, view, label, got, exp))

    print(f"\ndata rows: {len(doc)} / expected 14   strings checked: {checked} / expected 28")
    if len(doc) != 14:
        print("FAIL: row count mismatch")
        return 1
    if fails:
        print(f"FAIL: {len(fails)} mismatched string(s)")
        return 1
    print("RESULT: 14/14 rows, 28/28 strings identical -> S14 stored table matches the submitted table")
    return 0


if __name__ == "__main__":
    sys.exit(main())
