#!/usr/bin/env python
"""regen_tables_v3.py — v3 (corrected MOFA+) gene-set definition, Table_S4 format.
Sets (pre-registered rule, 2026-12-03): per view, the two factors with the
largest variance explained AND their view-attributed weights:
  F1-top44 <- weights_METH_v3 F1 (METH main, 57.8%)
  F2-top44 <- weights_RNA_v3  F2 (RNA main, 38.8%)
  F4-top44 <- weights_RNA_v3  F4 (RNA, 11.1%)
  F6-top44 <- weights_METH_v3 F6 (METH, 4.2%)
Output: geneset_test/Table_S4_gene_set_membership_v3.csv (manuscript-format copy
under manuscript/tables_v3/ is created only at REV9 packaging time).
"""
import pandas as pd, os

BASE = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
MOFA = f"{BASE}/m4_mofa"
DESEQ = f"{BASE}/deseq2"
OUT = f"{MOFA}/geneset_test"
os.makedirs(OUT, exist_ok=True)

SPEC = [("F1", "METH"), ("F2", "RNA"), ("F4", "RNA"), ("F6", "METH")]
w = {"METH": pd.read_csv(f"{MOFA}/mofa_multiomics_weights_METH_v3.csv", index_col=0),
     "RNA":  pd.read_csv(f"{MOFA}/mofa_multiomics_weights_RNA_v3.csv", index_col=0)}
deseq = pd.read_csv(f"{DESEQ}/m15_deseq2_overall_IVFvsPA_stageAdj.csv")
sym2 = {}
for _, r in deseq.iterrows():
    sym = str(r.get("gene_symbol", ""))
    if sym and not sym.startswith("ENSSSCG"):
        sym2[sym] = (r.get("log2FoldChange"), r.get("baseMean"), r.get("padj"))

rows = []
sets = {}
for fc, view in SPEC:
    genes = list(w[view][fc].abs().sort_values(ascending=False).head(44).index)
    sets[fc] = genes
    for rank, g in enumerate(genes):
        lfc, bm, padj = sym2.get(g, (None, None, None))
        rows.append({"factor": fc, "view": view, "rank": rank + 1, "gene": g,
                     **{f"{x}_member": fc == x for x in ["F1", "F2", "F4", "F6"]},
                     "log2FoldChange": lfc, "baseMean": bm, "padj": padj})
df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/Table_S4_gene_set_membership_v3.csv", index=False)

# overlap vs v2 sets + mappability stats
v2 = pd.read_csv("E:/Workbuddy/2026-07-27-11-58-27/manuscript/submission/tables/Table_S4_gene_set_membership.csv", skiprows=1)
lines = ["# v3 gene-set definition summary (2026-12-03)\n"]
deseq_syms = set(sym2.keys())
for fc, view in SPEC:
    g3 = set(sets[fc])
    # v2 factor names use same labels but RNA weights
    gv2 = set(v2.loc[v2["factor"] == fc, "gene"])
    mapped = g3 & deseq_syms
    lines.append(f"{fc}-top44 (v3 {view} weights): mapped_in_DESeq2={len(mapped)}/44 | "
                 f"overlap_with_v2_same_factor={len(g3 & gv2)}/44")
    inter_all = {a: len(g3 & set(v2.loc[v2['factor'] == a, 'gene'])) for a in ["F1","F3","F4","F6"]}
    lines.append(f"    overlap vs each v2 set: {inter_all}")
open(f"{OUT}/v3_geneset_definition_summary_2026-12-03.txt", "w").write("\n".join(lines))
print("\n".join(lines))
print("saved Table_S4_gene_set_membership_v3.csv")
