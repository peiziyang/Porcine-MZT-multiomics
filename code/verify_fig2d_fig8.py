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

print("=== Fig2D precise recompute (GSE164812 FPKM Wilcoxon) ===")
d = pd.read_csv(P("m3_ivf_vs_pa_results.csv"))
print("columns:", list(d.columns))
padj = d['padj']
lfc = d['log2FC_PA_vs_IVF']
n_sig = int((padj < 0.05).sum())
n_sig_abs05 = int(((padj < 0.05) & (lfc.abs() > 0.5)).sum())
down = int(((padj < 0.05) & (lfc < 0) & (lfc.abs() > 0.5)).sum())
up   = int(((padj < 0.05) & (lfc > 0) & (lfc.abs() > 0.5)).sum())
print(f"  padj<0.05 total            : {n_sig}")
print(f"  padj<0.05 & |log2FC|>0.5   : {n_sig_abs05}")
print(f"     of which PA-down (lfc<0): {down}")
print(f"     of which PA-up   (lfc>0): {up}")
# also check the 'significant' column meaning (it is a three-level string)
print("  significant (not 'NS') count :", int((d['significant'] != 'NS').sum()))
print("  significant col unique vals  :", d['significant'].unique()[:5])
# what threshold gives 186?
for thr in [0, 0.25, 0.5, 1.0]:
    c = int(((padj<0.05)&(lfc.abs()>thr)).sum())
    print(f"  padj<0.05 & |lfc|>{thr} : {c}")

print("\n=== Fig8 MOFA+ variance check ===")
r = pd.read_csv(P("m8_mofa_r2.csv"), index_col=0)
print(r.to_string())
tot = r['R2_pct'].sum()
print("  total variance explained (sum R2_pct):", round(tot,2))
if 'F1' in r.index:
    print("  F1 R2_pct:", round(r.loc['F1','R2_pct'],2))

print("\nDONE")
