#!/usr/bin/env python
"""Fast GO enrichment for MOFA+ factor top genes (v3 RECOMPUTE).

V3 change vs m16_factor_go_enrichment_v2.py:
  - Gene lists now read from the v3 curated gene-set table
      data/processed/m4_mofa/geneset_test/Table_S4_gene_set_membership_v3.csv
    taking factors F1/F2/F4/F6, each TOP44 genes (rank 1-44; this v3 table
    defines exactly 44 genes per factor), instead of factor_top_genes_v2.csv
    (top30 per factor/view direction).  All 44 genes per factor are used,
    NOT a top30 subset.  view labels are taken from the table itself
    (F1=METH, F2=RNA, F4=RNA, F6=METH).
  - Background, Fisher test, BH correction and streaming logic otherwise
    identical to v2.  Annotation files originally at E:/迅雷下载/ are no
    longer present; equivalent local NCBI dumps are used (see ANNO below).

Inputs:
  geneset_test/Table_S4_gene_set_membership_v3.csv (v3 factor top44 genes)
  rna_view_for_mofa.csv (background genes; UNCHANGED from v2)
  Sus_scrofa.gene_info.gz (pig symbol -> Entrez)
  gene2go.gz (only tax_id 9823 rows used)

Outputs (new *_v3 files; v2 products untouched):
  factor_go_enrichment_v3.csv
  factor_go_summary_v3.csv
"""

# --- archive portability ---------------------------------------------------
# The scripts were written against the author's local working tree. Every
# hard-coded root passes through _arch_base(), which returns the original path
# whenever it exists (so behaviour on the author's machine is unchanged) and
# otherwise maps it onto the extracted archive.
def _arch_base(p):
    import os as _o
    p = str(p)
    if _o.path.exists(p):
        return p
    _archive = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))
    _marker = "2026-07-27-11-58-27"
    if _marker in p:
        rel = p.split(_marker, 1)[1].lstrip("/\\").replace("\\", "/")
        # the archive stores processed/ at the repository root, not under data/
        if rel == "data" or rel.startswith("data/"):
            rel = rel[4:].lstrip("/")
        return _o.path.join(_archive, rel) if rel else _archive
    return p
# ---------------------------------------------------------------------------

import os, gzip, sys
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE   = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/processed/m4_mofa")
# Original v2 used E:/迅雷下载/{Sus_scrofa.gene_info.gz,gene2go.gz}; those paths
# no longer exist.  Use the equivalent local NCBI dumps that are present.
GENE_INFO = f"{BASE}/../../external/ncbi_gene/Sus_scrofa.gene_info.gz"   # data/external/ncbi_gene/
GENE2GO   = _arch_base("E:/Workbuddy/2026-11-10-10-30-38/pig_esc_mining/ref_gene_sets/gene2go.gz")

# ============== 1. Load background genes + symbol->entrez mapping ==============
print("Loading background + gene_info ...", flush=True)
rna_view = pd.read_csv(f"{BASE}/rna_view_for_mofa.csv", index_col=0)
bg_genes = set(rna_view.columns.str.upper())

# Stream gene_info: only pig (tax_id=9606 is human, 9823 is pig)
sym2entrez = {}
with gzip.open(GENE_INFO, "rt", encoding="utf-8") as f:
    header = f.readline()
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        gene_id = parts[1]     # GeneID
        symbol = parts[2]       # Symbol
        dbxrefs = parts[5] if len(parts) > 5 else ""
        sym2entrez[symbol.upper()] = gene_id
print(f"  {len(sym2entrez)} pig symbols -> Entrez", flush=True)

bg_entrez = set(sym2entrez[g] for g in bg_genes if g in sym2entrez)
print(f"  {len(bg_entrez)} of {len(bg_genes)} bg genes have Entrez", flush=True)

# ============== 2. Stream gene2go: only pig entries (tax_id=9823) ==============
print("Streaming gene2go.gz (pig only) ...", flush=True)
entrez2go = defaultdict(set)
go_names = {}
go_cats = {}
go_genes = defaultdict(set)  # GO_ID -> set of entrez genes in our bg
line_count = 0
with gzip.open(GENE2GO, "rt", encoding="utf-8") as f:
    for line in f:
        if line_count == 0:
            line_count += 1
            continue  # skip header
        if not line.startswith("9823\t"):  # Sus scrofa tax_id
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 5:
            continue
        entrez = parts[1]; go_id = parts[2]
        go_name = parts[5] if len(parts) > 5 else ""   # GO_term name
        go_cat = parts[7] if len(parts) > 7 else ""     # Category (BP/MF/CC)
        entrez2go[entrez].add(go_id)
        go_names[go_id] = go_name
        go_cats[go_id] = go_cat
        line_count += 1
        if line_count % 100000 == 0:
            print(f"  ... {line_count} pig GOs", flush=True)
print(f"  {line_count} pig GO rows, {len(entrez2go)} genes, {len(go_names)} terms", flush=True)

# Build reverse: GO -> genes
for eid, gos in entrez2go.items():
    for g in gos:
        go_genes[g].add(eid)
# Filter to bg
for g in list(go_genes.keys()):
    go_genes[g] = go_genes[g] & bg_entrez
    if not go_genes[g]:
        del go_genes[g]
print(f"  {len(go_genes)} GO terms with bg genes", flush=True)

# ============== 3. Load v3 factor top44 genes ==============
gs = pd.read_csv(f"{BASE}/geneset_test/Table_S4_gene_set_membership_v3.csv")
factors = ["F1", "F2", "F4", "F6"]   # the four factors retained in MOFA v3
top_rows = []
for fac in factors:
    sub = gs[gs["factor"] == fac].sort_values("rank")
    genes = [str(g).strip() for g in sub["gene"]]
    if len(genes) != 44:
        print(f"WARNING: {fac} has {len(genes)} genes (expected 44)", flush=True)
    view = str(sub["view"].iloc[0]) if len(sub) else "NA"
    top_rows.append({
        "factor": fac,
        "view": view,                 # F1=METH, F2=RNA, F4=RNA, F6=METH (from v3 table)
        "genes": ";".join(genes),
        "abs_mean_weight": np.nan,    # not applicable to v3 table
    })
top_df = pd.DataFrame(top_rows)
print(f"  v3 gene sets: {len(top_df)} factors, TOP44 each: "
      f"{[(r['factor'], r['view'], len(r['genes'].split(';'))) for _, r in top_df.iterrows()]}",
      flush=True)

# ============== 4. Enrichment ==============
print("\nRunning enrichment ...", flush=True)
all_rows = []

for _, row in top_df.iterrows():
    factor = row["factor"]; view = row["view"]
    sym_list = [s.strip() for s in str(row["genes"]).split(";") if s]
    sig_entrez = set()
    for s in sym_list:
        if s.upper() in sym2entrez:
            sig_entrez.add(sym2entrez[s.upper()])
    sig_in_bg = sig_entrez & bg_entrez
    if len(sig_in_bg) < 3:
        print(f"  {factor} {view}: only {len(sig_in_bg)} mapped, skip", flush=True)
        continue

    for go_id, go_entrez in go_genes.items():
        a = len(sig_in_bg & go_entrez)
        if a == 0:
            continue
        b = len(go_entrez) - a
        c = len(sig_in_bg) - a
        d = len(bg_entrez) - a - b - c
        _, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        all_rows.append({
            "factor": factor, "view": view,
            "GO_ID": go_id, "GO_term": go_names.get(go_id, ""),
            "GO_category": go_cats.get(go_id, ""),
            "k_sig": a, "k_bg": len(go_entrez),
            "n_sig": len(sig_in_bg), "n_bg": len(bg_entrez),
            "p_raw": p, "n_genes_sig_total": len(sig_in_bg),
        })
    print(f"  {factor} {view}: {len(sig_in_bg)} sig genes, tested {len(go_genes)} GO terms",
          flush=True)

if not all_rows:
    print("FATAL: no enrichment rows produced")
    sys.exit(1)

enr = pd.DataFrame(all_rows)
# BH correction
_, q, _, _ = multipletests(enr["p_raw"], method="fdr_bh")
enr["q_bh"] = q
enr = enr.sort_values("p_raw")
enr.to_csv(f"{BASE}/factor_go_enrichment_v3.csv", index=False)
print(f"\nSaved: {len(enr)} rows to factor_go_enrichment_v3.csv", flush=True)

# Summary: per factor per view
summary = []
for (fac, view), grp in enr.groupby(["factor", "view"]):
    n_q05 = (grp["q_bh"] < 0.05).sum()
    best = grp.iloc[0]
    summary.append({
        "factor": fac, "view": view,
        "n_q05": n_q05, "n_raw_p005": (grp["p_raw"] < 0.005).sum(),
        "n_raw_p001": (grp["p_raw"] < 0.001).sum(),
        "best_term": f"{best['GO_ID']} {best['GO_term']}",
        "best_p": best["p_raw"], "best_q": best["q_bh"],
    })
summary_df = pd.DataFrame(summary)
summary_df.to_csv(f"{BASE}/factor_go_summary_v3.csv", index=False)

print("\n=== SUMMARY ===")
for _, r in summary_df.iterrows():
    print(f"  {r['factor']} {r['view']}: q<0.05={r['n_q05']} "
          f"raw<0.005={r['n_raw_p005']} raw<0.001={r['n_raw_p001']} "
          f"best={r['best_term'][:60]}")
print("\nDONE.")