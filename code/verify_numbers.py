#!/usr/bin/env python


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
import os, pandas as pd
BASE = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed")
P = lambda *x: os.path.join(BASE, *x)

print("=== Fig2D: IVF vs PA (GSE164812 FPKM Wilcoxon) ===")
d = pd.read_csv(P("m3_ivf_vs_pa_results.csv"))
# `significant` holds the strings 'NS' / 'Up (PA>IVF)' / 'Down (PA<IVF)'.
# Testing it with `== True` returns False on every row (and `.astype(bool)`
# returns True on every row), so the significance state is read from the boolean
# `is_significant` column when it is present and otherwise as `!= 'NS'`.
SIG = (d['is_significant'].astype(bool) if 'is_significant' in d.columns
       else d['significant'] != 'NS')
sig = d[SIG]
print("  total rows:", len(d))
print("  significant:", int(SIG.sum()))
print("  padj<0.05:", int((d['padj']<0.05).sum()))
# PA-down = log2FC_PA_vs_IVF < 0
print("  PA-down (log2FC<0 & sig):", int(((d['log2FC_PA_vs_IVF']<0)&SIG).sum()))
print("  PA-up   (log2FC>0 & sig):", int(((d['log2FC_PA_vs_IVF']>0)&SIG).sum()))
# with |log2FC|>0.5
m = SIG & (d['log2FC_PA_vs_IVF'].abs()>0.5)
print("  |log2FC|>0.5 & sig:", int(m.sum()), " down:", int((m&(d['log2FC_PA_vs_IVF']<0)).sum()), " up:", int((m&(d['log2FC_PA_vs_IVF']>0)).sum()))

print("\n=== Fig3: Early vs Late pseudobulk DESeq2 (GSE168106) ===")
d = pd.read_csv(P("m3_deseq2_results_early_vs_late.csv"))
deg = (d['padj']<0.05)&(d['log2FoldChange'].abs()>1)
print("  genes tested:", len(d))
print("  DEGs (padj<0.05, |log2FC|>1):", int(deg.sum()))
print("   up (late>early):", int((deg&(d['log2FoldChange']>0)).sum()))
print("   down:", int((deg&(d['log2FoldChange']<0)).sum()))

print("\n=== Fig5: pySCENIC regulons ===")
try:
    a = pd.read_csv(P("pyscenic_out","aucell_scores_full.csv"), index_col=0)
    print("  AUCell matrix shape (cells x regulons):", a.shape)
except Exception as e:
    print("  err", e)
# regulons count from regulons_ctx
for fn in ["regulons_ctx.csv","aucell_scores.csv"]:
    fp = P("pyscenic_out", fn)
    if os.path.exists(fp):
        r = pd.read_csv(fp, index_col=0) if fn.endswith('csv') else None
        print(f"  {fn} shape:", r.shape if r is not None else '?')

print("\n=== Fig8: MOFA+ variance ===")
for fn in ["m8_mofa_r2.csv","m8_mofa_loadings.csv"]:
    fp = P(fn)
    if os.path.exists(fp):
        r = pd.read_csv(fp, index_col=0)
        print(f"  {fn} shape:", r.shape)
        print("    cols:", list(r.columns)[:6])

print("\n=== Fig2/Fig7 trajectory means (m5) ===")
for fn in ["m5_top50_divergent_genes.csv","m5_trajectory_comparison.png","m5_waddington_ot.png"]:
    print("  ", "OK" if os.path.exists(P(fn)) else "MISSING", fn)
# try rss results
fp = P("m9_lineage_rss_results.csv")
if os.path.exists(fp):
    r = pd.read_csv(fp)
    print("  m9 rss shape:", r.shape, "cols:", list(r.columns)[:8])
