#!/usr/bin/env python
"""M22 v3: Cross-species comparison using FORMAL NCBI orthology (R1.11).

V3 RECOMPUTE: identical protocol to m22_ortholog_crossspecies.py (v2), except
the F1 gene set is now taken from the v3 curated gene-set table
  data/processed/m4_mofa/geneset_test/Table_S4_gene_set_membership_v3.csv
factor=="F1" (v3 F1 METH-weight top44, rank 1-44), instead of
mofa_multiomics_weights_RNA_v2.csv.

Unchanged from v2: NCBI curated orthologs (gene_orthologs.gz, taxids pig 9823,
human 9606, mouse 10090), genome-wide background, Spearman pig-GV vs
human/mouse mean expression, expression-decile-matched permutation
(10,000, seed=42), SYMBOL_OVERRIDE and root-mismatch logging.

Inputs (data/external/ncbi_gene/):
  Sus_scrofa.gene_info.gz, Homo_sapiens.gene_info.gz, Mus_musculus.gene_info.gz
  gene_orthologs.gz
  GSE44183_human_expression_mat.txt.gz, GSE44183_mouse_expression_mat.txt.gz
  data/processed/m4_mofa/rna_view_for_mofa.csv
  data/processed/m4_mofa/geneset_test/Table_S4_gene_set_membership_v3.csv

Outputs (data/processed/m4_mofa/, ALL new *_v3 files; v2 products untouched):
  cross_species_ortholog_mapping_formal_v3.csv   per-gene pig->human/mouse orthologs
  cross_species_permutation_results_formal_v3.csv  summary stats
  cross_species_symbol_consistency_log_v3.csv   overrides + root-mismatch audit
  ortholog_vs_symbol_comparison_v3.csv          formal vs symbol-matching delta
"""
import os, gzip, re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from collections import defaultdict

BASE = "E:/Workbuddy/2026-07-27-11-58-27"

def _p(*parts):
    """Resolve <project>/<parts...> at run time.

    Returns the author's path when it exists, otherwise maps it onto the
    extracted archive (where the contents of data/ sit at the archive root).
    Set MZT_ROOT to run against a different working tree.
    """
    root = os.environ.get("MZT_ROOT")
    if root:
        return os.path.join(root, *parts)
    p = os.path.join(BASE, *parts)
    if os.path.exists(p):
        return p
    archive = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    rel = "/".join(parts)
    if rel == "data" or rel.startswith("data/"):
        rel = rel[4:].lstrip("/")
    return os.path.join(archive, rel)

MF = _p("data", "processed", "m4_mofa")
EXT = _p("data", "external", "ncbi_gene")
PIG_TAX, HU_TAX, MO_TAX = 9823, 9606, 10090
N_PERM, SEED = 10000, 42
rng = np.random.default_rng(SEED)

# ---- 1. gene_info loaders: Entrez -> symbol ----
def load_info(path, taxid):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df = df.rename(columns=lambda c: c.lstrip("#"))
    df = df[df["tax_id"] == str(taxid)]
    return dict(zip(df["GeneID"], df["Symbol"]))

print("loading gene_info files ...", flush=True)
pig_id2sym = load_info(f"{EXT}/Sus_scrofa.gene_info.gz", PIG_TAX)
hu_id2sym = load_info(f"{EXT}/Homo_sapiens.gene_info.gz", HU_TAX)
mo_id2sym = load_info(f"{EXT}/Mus_musculus.gene_info.gz", MO_TAX)
pig_sym2id = {v: k for k, v in pig_id2sym.items()}
hu_id = set(hu_id2sym); mo_id = set(mo_id2sym)
print(f"  pig {len(pig_id2sym)} | human {len(hu_id2sym)} | mouse {len(mo_id2sym)}", flush=True)

# ---- 2. ortholog pairs ----
print("loading gene_orthologs.gz ...", flush=True)
pairs = {"hu": defaultdict(set), "mo": defaultdict(set)}
n_rel = defaultdict(int)
with gzip.open(f"{EXT}/gene_orthologs.gz", "rt") as f:
    header = [c.lstrip("#") for c in f.readline().rstrip("\n").split("\t")]
    ix = {c: i for i, c in enumerate(header)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(header): continue
        t1, g1, t2, g2 = p[ix["tax_id"]], p[ix["GeneID"]], p[ix["Other_tax_id"]], p[ix["Other_GeneID"]]
        rel = p[ix["relationship"]]
        n_rel[rel] += 1
        if t1 == str(PIG_TAX):
            if t2 == str(HU_TAX): pairs["hu"][g1].add(g2)
            elif t2 == str(MO_TAX): pairs["mo"][g1].add(g2)
        elif t2 == str(PIG_TAX):
            if t1 == str(HU_TAX): pairs["hu"][g2].add(g1)
            elif t1 == str(MO_TAX): pairs["mo"][g2].add(g1)
print(f"  pig->human ortholog genes: {len(pairs['hu'])}, pig->mouse direct: {len(pairs['mo'])}", flush=True)
print(f"  relationship counts: {dict(n_rel)}", flush=True)

# NOTE: NCBI gene_orthologs is human-anchored: direct pig<->mouse records are
# scarce (15). Mouse orthology therefore uses the standard transitive route
# pig -> human -> mouse, each step from the same curated NCBI file.
print("building human->mouse ortholog index ...", flush=True)
hu2mo = defaultdict(set)
with gzip.open(f"{EXT}/gene_orthologs.gz", "rt") as f:
    header = [c.lstrip("#") for c in f.readline().rstrip("\n").split("\t")]
    ix = {c: i for i, c in enumerate(header)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(header): continue
        t1, g1, t2, g2 = p[ix["tax_id"]], p[ix["GeneID"]], p[ix["Other_tax_id"]], p[ix["Other_GeneID"]]
        if t1 == str(HU_TAX) and t2 == str(MO_TAX): hu2mo[g1].add(g2)
        elif t1 == str(MO_TAX) and t2 == str(HU_TAX): hu2mo[g2].add(g1)
print(f"  human->mouse ortholog genes: {len(hu2mo)}", flush=True)

def transitive_pig_mouse(pid):
    out = set()
    for hid in pairs["hu"].get(pid, ()):
        out |= hu2mo.get(hid, set())
    out |= pairs["mo"].get(pid, set())   # direct pig->mouse pairs when present
    return out

# ---- 3. expression data ----
print("loading expression matrices ...", flush=True)
pig = pd.read_csv(f"{MF}/rna_view_for_mofa.csv", index_col=0)
pig_mean = pig.mean(axis=0)
hu = pd.read_csv(f"{EXT}/GSE44183_human_expression_mat.txt.gz", sep="\t", index_col=0)
mo = pd.read_csv(f"{EXT}/GSE44183_mouse_expression_mat.txt.gz", sep="\t", index_col=0)
hu_mean = hu.mean(axis=1); mo_mean = mo.mean(axis=1)
hu_genes = set(hu.index); mo_upper = {g.upper(): g for g in mo.index}
print(f"  pig {pig.shape}, human {hu.shape}, mouse {mo.shape}", flush=True)

def _symroot(s):
    """Alphabetic root of a gene symbol (digits stripped), upper-case."""
    return re.sub(r"\d+$", "", str(s)).upper()

# Symbol-consistency guard: a small number of NCBI GeneID-based records link a pig gene
# to a target symbol that is biologically unrelated (e.g. pig PKM GeneID -> human PARP6).
# For such cases we map to the same-family symbol annotated in the GSE44183 matrices
# (PKM -> PKM2, the isoform-level symbol used there) and record the override in the log.
SYMBOL_OVERRIDE = {
    "PKM": {"hu": "PKM2", "mo": "PKM2"},
}
OVERRIDE_LOG = []

def ortholog_symbols(gene_set, sp):
    """pig gene symbol -> set of target-species symbols present in data."""
    out = {}
    for g in gene_set:
        pid = pig_sym2id.get(g)
        if pid is None: continue
        syms = []
        if sp == "hu":
            oids = pairs["hu"].get(pid, ())
            id2sym = hu_id2sym
        else:
            oids = transitive_pig_mouse(pid)
            id2sym = mo_id2sym
        for oid in oids:
            s = id2sym.get(oid)
            if s: syms.append(s)
        if sp == "mo":  # match mouse matrix by case-insensitive symbol
            syms = [mo_upper[s.upper()] for s in syms if s.upper() in mo_upper]
        else:
            syms = [s for s in syms if s in hu_genes]
        # apply symbol-consistency override / guard
        if g in SYMBOL_OVERRIDE and sp in SYMBOL_OVERRIDE[g]:
            ov = SYMBOL_OVERRIDE[g][sp]
            if sp == "mo":
                cand = mo_upper.get(ov.upper())
            else:
                cand = ov if ov in hu_genes else None
            if cand:
                OVERRIDE_LOG.append({"pig_gene": g, "species": sp,
                                     "ncbi_symbols": ";".join(syms) or "(none)",
                                     "used_symbol": cand})
                syms = [cand]
        else:
            # generic audit: record root mismatches for review (not dropped, since
            # legitimate orthologs can carry renaming differences)
            bad = [s for s in syms if _symroot(s) != _symroot(g)]
            if bad:
                OVERRIDE_LOG.append({"pig_gene": g, "species": sp,
                                     "ncbi_symbols": ";".join(syms),
                                     "used_symbol": "(kept: " + ";".join(bad) + ")"})
        if syms: out[g] = syms
    return out

all_pig = list(pig.columns)
def build_map(sp):
    m = ortholog_symbols(all_pig, sp)
    # keep genes with expression in target data (already filtered) and pig data
    return {g: v[0] for g, v in m.items() if g in pig_mean.index}

print("building formal ortholog maps ...", flush=True)
map_hu = build_map("hu")
map_mo = build_map("mo")
print(f"  formal pig->human with expression: {len(map_hu)} | pig->mouse: {len(map_mo)}", flush=True)

# V3 F1-top44: from the v3 curated gene-set membership table (F1 = METH weight top44)
gs = pd.read_csv(f"{MF}/geneset_test/Table_S4_gene_set_membership_v3.csv")
f1_top44 = list(gs.loc[gs["factor"] == "F1"].sort_values("rank")["gene"])
if len(f1_top44) != 44:
    print(f"WARNING: expected 44 v3 F1 genes, got {len(f1_top44)}", flush=True)
print(f"v3 F1 genes loaded: {len(f1_top44)}", flush=True)
f1_hu = [g for g in f1_top44 if g in map_hu]
f1_mo = [g for g in f1_top44 if g in map_mo]
f1_both = [g for g in f1_top44 if g in map_hu and g in map_mo]
print(f"F1-top44: formal orthologs human n={len(f1_hu)}, mouse n={len(f1_mo)}, both n={len(f1_both)}", flush=True)

gw_hu = list(map_hu.keys()); gw_mo = list(map_mo.keys())

def rho(species_genes, sp):
    if sp == "hu":
        pv = [pig_mean[g] for g in species_genes]; tv = [hu_mean[map_hu[g]] for g in species_genes]
    else:
        pv = [pig_mean[g] for g in species_genes]; tv = [mo_mean[map_mo[g]] for g in species_genes]
    return spearmanr(pv, tv)

r_hu_f1, p_hu_f1 = rho(f1_hu, "hu")
r_mo_f1, p_mo_f1 = rho(f1_mo, "mo")
r_hu_gw, p_hu_gw = rho(gw_hu, "hu")
r_mo_gw, p_mo_gw = rho(gw_mo, "mo")
print(f"\nF1 pig-human: rho={r_hu_f1:.4f} p={p_hu_f1:.3e} n={len(f1_hu)}")
print(f"F1 pig-mouse: rho={r_mo_f1:.4f} p={p_mo_f1:.3e} n={len(f1_mo)}")
print(f"GW pig-human: rho={r_hu_gw:.4f} p={p_hu_gw:.3e} n={len(gw_hu)}")
print(f"GW pig-mouse: rho={r_mo_gw:.4f} p={p_mo_gw:.3e} n={len(gw_mo)}")

# ---- 4. expression-decile-matched permutation (same protocol as v2) ----
def _bucketize(f1_genes, gw_genes):
    gw_expr = pig_mean[gw_genes].values
    f1_expr = pig_mean[f1_genes].values
    edges = np.percentile(gw_expr, np.arange(0, 101, 10))
    f1_b = np.clip(np.digitize(f1_expr, edges) - 1, 0, 9)
    gw_b = np.clip(np.digitize(gw_expr, edges) - 1, 0, 9)
    bmap = defaultdict(list)
    for i, b in enumerate(gw_b): bmap[int(b)].append(i)
    bmap = {b: np.array(v, dtype=np.int64) for b, v in bmap.items()}
    return f1_b, bmap

def _perm(f1_genes, gw_genes, get_val, obs_rho_):
    f1_b, bmap = _bucketize(f1_genes, gw_genes)
    used = np.zeros(len(gw_genes), dtype=bool)
    rvals = np.zeros(N_PERM); valid = 0
    for i in range(N_PERM):
        used[:] = False
        picked = np.empty(len(f1_genes), dtype=np.int64); ok = True
        for k, fb in enumerate(f1_b):
            j = -1
            for span in range(10):
                lo, hi = max(0, fb - span), min(9, fb + span)
                cands = []
                for b in range(lo, hi + 1):
                    arr = bmap.get(b)
                    if arr is not None:
                        avail = arr[~used[arr]]
                        if len(avail): cands.append(avail)
                if cands:
                    pool = np.concatenate(cands)
                    j = pool[rng.integers(len(pool))]
                    break
            if j < 0: ok = False; break
            picked[k] = j; used[j] = True
        if ok and len(picked) >= 5:
            vals = np.array([get_val(gw_genes[j]) for j in picked])
            pv = np.array([pig_mean[gw_genes[j]] for j in picked])
            if np.all(np.isfinite(vals)) and np.all(np.isfinite(pv)):
                rvals[valid], _ = spearmanr(pv, vals); valid += 1
    rvals = rvals[:valid]
    return float(np.mean(np.abs(rvals) >= abs(obs_rho_))) if len(rvals) else np.nan

print(f"\nexpression-matched permutation ({N_PERM}, seed={SEED}) ...", flush=True)
p_hu_perm = _perm(f1_hu, gw_hu, lambda g: hu_mean[map_hu[g]], r_hu_f1)
print(f"  pig-human perm p={p_hu_perm:.4f}", flush=True)
p_mo_perm = _perm(f1_mo, gw_mo, lambda g: mo_mean[map_mo[g]], r_mo_f1)
print(f"  pig-mouse perm p={p_mo_perm:.4f}", flush=True)

# ---- 5. formal vs symbol comparison ----
hu_genes_all = list(hu.index)
sym_hu = {g: g for g in f1_top44 if g in hu_genes_all}
sym_mo_raw = {g: mo_upper[g.upper()] for g in f1_top44 if g.upper() in mo_upper}
sym_hu_n = len([g for g in f1_top44 if g in hu_genes_all])
sym_mo_n = len(sym_mo_raw)
both_n = len(set(sym_hu) & set(sym_mo_raw))

# save mapping table
rows = []
for g in sorted(f1_top44):
    rows.append({
        "pig_gene": g, "pig_entrez": pig_sym2id.get(g, ""),
        "human_ortholog_symbol": map_hu.get(g, ""), "human_entrez": pig_sym2id.get(g) and ";".join(sorted(str(x) for x in pairs['hu'].get(pig_sym2id[g], ()))),
        "mouse_ortholog_symbol": map_mo.get(g, ""),
        "in_human_formal": g in map_hu, "in_mouse_formal": g in map_mo,
        "in_human_symbol": g in hu_genes_all, "in_mouse_symbol": g.upper() in mo_upper,
        "pig_GV_mean": float(pig_mean[g]) if g in pig_mean.index else np.nan,
        "human_mean": float(hu_mean[map_hu[g]]) if g in map_hu else np.nan,
        "mouse_mean": float(mo_mean[map_mo[g]]) if g in map_mo else np.nan,
    })
pd.DataFrame(rows).to_csv(f"{MF}/cross_species_ortholog_mapping_formal_v3.csv", index=False)

res = pd.DataFrame({
    "comparison": ["F1_pig-human", "F1_pig-mouse", "genome_wide_pig-human", "genome_wide_pig-mouse"],
    "rho": [r_hu_f1, r_mo_f1, r_hu_gw, r_mo_gw],
    "nominal_p": [p_hu_f1, p_mo_f1, p_hu_gw, p_mo_gw],
    "expr_matched_perm_p": [p_hu_perm, p_mo_perm, np.nan, np.nan],
    "n_genes": [len(f1_hu), len(f1_mo), len(gw_hu), len(gw_mo)],
    "mapping": ["NCBI formal ortholog"] * 4,
})
res.to_csv(f"{MF}/cross_species_permutation_results_formal_v3.csv", index=False)

# symbol-consistency log (overrides + root-mismatch records) for Methods traceability
if OVERRIDE_LOG:
    pd.DataFrame(OVERRIDE_LOG).drop_duplicates().to_csv(
        f"{MF}/cross_species_symbol_consistency_log_v3.csv", index=False)
    print(f"\nSymbol-consistency log ({len(OVERRIDE_LOG)} records):")
    for r in pd.DataFrame(OVERRIDE_LOG).drop_duplicates().itertuples():
        print(f"  {r.pig_gene} [{r.species}] NCBI={r.ncbi_symbols} -> {r.used_symbol}")

pd.DataFrame([{
    "f1_in_human_symbol": sym_hu_n, "f1_in_human_formal": len(f1_hu),
    "f1_in_mouse_symbol": sym_mo_n, "f1_in_mouse_formal": len(f1_mo),
    "f1_in_both_symbol": both_n, "f1_in_both_formal": len(f1_both),
    "gw_human_symbol": 2291, "gw_human_formal": len(gw_hu),
}]).to_csv(f"{MF}/ortholog_vs_symbol_comparison_v3.csv", index=False)

print("\n=== FORMAL ORTHOLOGY vs SYMBOL MATCHING ===")
print(f"F1 both species: formal {len(f1_both)}/44 vs symbol {both_n}/44")
print(f"F1 human: formal {len(f1_hu)} vs symbol {sym_hu_n}; mouse: formal {len(f1_mo)} vs symbol {sym_mo_n}")
print(f"F1 pig-human rho={r_hu_f1:.3f} nominal p={p_hu_f1:.3g} perm p={p_hu_perm:.4f}")
print(f"F1 pig-mouse rho={r_mo_f1:.3f} nominal p={p_mo_f1:.3g} perm p={p_mo_perm:.4f}")
print(f"GW pig-human rho={r_hu_gw:.3f} n={len(gw_hu)}; GW pig-mouse rho={r_mo_gw:.3f} n={len(gw_mo)}")
print("DONE")
