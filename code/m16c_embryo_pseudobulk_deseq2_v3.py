#!/usr/bin/env python
"""M16c v3: Embryo-level pseudobulk DESeq2 gene-set test on v3 MOFA gene sets.

Derived from scripts/m16c_embryo_pseudobulk_deseq2.py (v2 analysis).
Only change: gene sets are read from Table_S4_gene_set_membership_v3.csv,
where the four sets are F1/F2/F4/F6 (no F3; v3 F6 is the stage-declining
METH program that replaces v2 F3). Bootstrap now runs for ALL four factors.
All other logic (salmon counts, SRR->embryo mapping, pseudobulk aggregation,
DESeq2 style design ~ stage + condition, expression-matched permutation
N=10000 seed=42, embryo bootstrap B=200) is unchanged.

Output: data/processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/
"""
import os, glob, gzip, re, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import warnings
warnings.filterwarnings('ignore')

BASE = "E:/Workbuddy/2026-07-27-11-58-27"
OUTDIR = os.path.join(BASE, "data", "processed", "salmon_out")
GTF = os.path.join(BASE, "data", "reference", "Sus_scrofa.Sscrofa11.1.113.withZGA.gtf.gz")
RES = os.path.join(BASE, "data", "processed", "m4_mofa", "geneset_test", "embryo_pseudobulk_deseq2_v3")
GS = os.path.join(BASE, "data", "processed", "m4_mofa", "geneset_test",
                  "Table_S4_gene_set_membership_v3.csv")
FACTORS = ['F1', 'F2', 'F4', 'F6']
os.makedirs(RES, exist_ok=True)
rng = np.random.default_rng(42)

# ---------- 1. gene-level counts (m15 logic) ----------
tx2gene, gene_symbol = {}, {}
with gzip.open(GTF, 'rt') as f:
    for line in f:
        if 'transcript_id' not in line:
            continue
        tid_m = re.search(r'transcript_id "([^"]+)"', line)
        gid_m = re.search(r'gene_id "([^"]+)"', line)
        gnm_m = re.search(r'gene_name "([^"]+)"', line)
        if tid_m and gid_m:
            tx2gene[tid_m.group(1).split('.')[0]] = gid_m.group(1)
            gene_symbol[gid_m.group(1)] = gnm_m.group(1) if gnm_m else gid_m.group(1)

quant_dirs = [d for d in os.listdir(OUTDIR) if os.path.exists(os.path.join(OUTDIR, d, "quant.sf"))]
all_counts = {}
for d in sorted(quant_dirs):
    srr = d.split('_')[0]
    q = pd.read_csv(os.path.join(OUTDIR, d, "quant.sf"), sep='\t', index_col=0)
    q.index = q.index.str.replace(r'\.\d+$', '', regex=True)
    g = q.index.map(tx2gene)
    q = q[g.notna()]
    all_counts[srr] = q.groupby(g[g.index].values if False else g)['NumReads'].sum()
counts = pd.DataFrame(all_counts).fillna(0.0).round().astype('int64')
counts.index.name = 'gene'
print("gene-level counts:", counts.shape, flush=True)

meta_raw = pd.read_csv(os.path.join(OUTDIR, "sra_metadata.tsv"), sep='\t')
meta = pd.DataFrame({
    'condition': meta_raw['sample_title'].str.extract(r'^(IVF|PA)'),
    'stage': meta_raw['sample_title'].str.extract(r'(\d) cell'),
}, index=meta_raw['run_accession'])
counts = counts[meta.index]

# ---------- 2. SRR -> embryo mapping via correlation with author matrix ----------
with gzip.open(os.path.join(BASE, "data/GSE164812/GSE164812_gene_FPKM_matrix.txt.gz"), 'rt') as f:
    fpm = pd.read_csv(f, sep='\t', index_col=0)
fpm = fpm[[c for c in fpm.columns if str(c).split()[0] in ('IVF', 'PA')]]
shared = [g for g in fpm.index if g in counts.index]
sub_counts = np.log2(counts.loc[shared] + 1)
sub_fpm = np.log2(fpm.loc[shared] + 1)
corr = pd.DataFrame(index=sub_counts.columns, columns=sub_fpm.columns, dtype=float)
for s in corr.index:
    corr.loc[s] = [spearmanr(sub_counts[s], sub_fpm[c]).statistic for c in sub_fpm.columns]
best = corr.idxmax(axis=1)
best_r = corr.max(axis=1)
uniq = best.value_counts()
assert (uniq <= 1).all(), f"mapping not bijective: {uniq[uniq>1]}"
print(f"SRR->embryo mapping: {len(best)} samples, r range {best_r.min():.3f}-{best_r.max():.3f}", flush=True)
pd.DataFrame({'srr': best.index, 'embryo_column': best.values, 'spearman_r': best_r.values}).to_csv(
    os.path.join(RES, "srr_to_embryo_mapping_v3.csv"), index=False)

# ---------- 3. pseudobulk (sum counts within embryo) ----------
embryo_of = {srr: best[srr] for srr in best.index}
meta['embryo'] = meta.index.map(embryo_of)
meta['stage'] = 'c' + meta['stage']   # categorical stages c1,c2,c4,c8
pseudo = pd.DataFrame(index=counts.index)
for emb, grp in meta.groupby('embryo'):
    pseudo[emb] = counts[grp.index].sum(axis=1)
print("pseudobulk:", pseudo.shape, flush=True)
pseudo.to_csv(os.path.join(RES, "pseudobulk_counts_per_embryo_v3.csv"))

keep_genes = ((pseudo >= 10).sum(axis=1) >= 3)
counts_f = pseudo[keep_genes]
print("genes after filter:", counts_f.shape[0], flush=True)

# ---------- 4. embryo-level DESeq2 ----------
# v3 fix: meta is indexed by SRR, but counts_f columns are embryo labels.
# Build embryo-level metadata explicitly (same aggregation as m16d).
meta_emb = meta.groupby('embryo').agg({'condition': 'first', 'stage': 'first'}).loc[counts_f.columns]
dds = DeseqDataSet(counts=counts_f.T.astype(float), metadata=meta_emb,
                   design="~ stage + condition")
dds.deseq2()
stat = DeseqStats(dds, contrast=["condition", "PA", "IVF"])
stat.summary()
res = stat.results_df.rename_axis('gene').reset_index()
res['gene_symbol'] = res['gene'].map(gene_symbol)
res.to_csv(os.path.join(RES, "deseq2_embryo_level_PAvsIVF_stageAdj_v3.csv"), index=False)
print("DESeq2 embryo-level done:", res.shape, flush=True)

# ---------- 5. gene-set test (same protocol as Table 2) ----------
MF = os.path.join(BASE, "data", "processed", "m4_mofa")
lfc_by_sym = {}
for _, r in res.iterrows():
    if isinstance(r['gene_symbol'], str) and not r['gene_symbol'].startswith('ENSSSCG'):
        lfc_by_sym[r['gene_symbol']] = float(r['log2FoldChange'])
pig = pd.read_csv(os.path.join(MF, "rna_view_for_mofa.csv"), index_col=0)
pig_mean = pig.mean(axis=0)
bg_genes = [g for g in lfc_by_sym if g in pig_mean.index]
bg_expr = pig_mean[bg_genes].values
bg_lfc = np.array([lfc_by_sym[g] for g in bg_genes])
edges = np.percentile(bg_expr, np.arange(0, 101, 10))
bg_bucket = np.clip(np.digitize(bg_expr, edges) - 1, 0, 9)
from collections import defaultdict
bmap = defaultdict(list)
for i, b in enumerate(bg_bucket):
    bmap[int(b)].append(i)
bmap = {b: np.array(v) for b, v in bmap.items()}

# v3 gene sets: header row present; factor column defines the four sets.
s4 = pd.read_csv(GS)
assert set(s4['factor'].unique()) == set(FACTORS), s4['factor'].unique()
for fac in FACTORS:
    assert set(s4[s4['factor'] == fac]['gene']) == set(s4[s4[fac + '_member'] == True]['gene']), fac
N_PERM = 10000

def gene_set_test(genes):
    genes_in = [g for g in genes if g in lfc_by_sym]
    obs_expr = []
    for g in genes_in:
        obs_expr.append(pig_mean[g] if g in pig_mean.index else bg_expr.mean())
    obs_b = np.clip(np.digitize(np.array(obs_expr), edges) - 1, 0, 9)
    obs = float(np.mean([lfc_by_sym[g] for g in genes_in]))
    n = len(genes_in)
    rho = np.zeros(N_PERM); used = np.zeros(len(bg_genes), dtype=bool); valid = 0
    for i in range(N_PERM):
        used[:] = False
        picked = np.empty(n, dtype=np.int64); ok = True
        for k, fb in enumerate(obs_b):
            j = -1
            for span in range(10):
                lo, hi = max(0, fb - span), min(9, fb + span)
                cands = [bmap[b][~used[bmap[b]]] for b in range(lo, hi + 1) if b in bmap]
                cands = [c for c in cands if len(c)]
                if cands:
                    pool = np.concatenate(cands)
                    j = pool[rng.integers(len(pool))]
                    break
            if j < 0:
                ok = False; break
            picked[k] = j; used[j] = True
        if ok:
            rho[valid] = bg_lfc[picked].mean(); valid += 1
    rho = rho[:valid]
    p = (1 + np.sum(np.abs(rho) >= abs(obs))) / (1 + valid)
    return obs, p, n, valid

rows = []
for fac in FACTORS:
    genes = s4[s4['factor'] == fac]['gene'].tolist()
    obs, p, n, valid = gene_set_test(genes)
    rows.append({'gene_set': fac, 'mapped_n': n, 'obs_mean_log2FC_embryoPseudo': obs,
                 'empirical_p': p, 'n_valid_perm': valid, 'n_perm': N_PERM, 'seed': 42})
    print(f"{fac}: obs={obs:.3f} p={p:.4f} (mapped {n})", flush=True)
out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "geneset_test_embryo_pseudobulk_v3.csv"), index=False)

# ---------- 6. bootstrap over embryos (B=200) for ALL FOUR factors ----------
# Each of the 200 embryo-resamples is fitted once; the mean log2FC of every
# v3 gene set is then summarised from the same fit (B identical to v2).
B = 200
f_in = {}
for fac in FACTORS:
    genes = s4[s4['factor'] == fac]['gene'].tolist()
    ids = [g for g, s in gene_symbol.items() if s in genes]
    f_in[fac] = [g for g in ids if g in counts_f.index]
boot_cols = {f'boot_mean_log2FC_{fac}': [] for fac in FACTORS}
for b in range(B):
    cols = []
    for s in ['c1', 'c2', 'c4', 'c8']:
        ivf = [c for c in counts_f.columns if meta.loc[c, 'condition'] == 'IVF' and meta.loc[c, 'stage'] == s]
        pa = [c for c in counts_f.columns if meta.loc[c, 'condition'] == 'PA' and meta.loc[c, 'stage'] == s]
        cols += list(rng.choice(ivf, len(ivf), replace=True)) + list(rng.choice(pa, len(pa), replace=True))
    try:
        dds_b = DeseqDataSet(counts=counts_f[cols].T.astype(float),
                             metadata=meta_emb.loc[cols], design="~ stage + condition")
        dds_b.deseq2()
        st = DeseqStats(dds_b, contrast=["condition", "PA", "IVF"])
        st.summary()
        r = st.results_df
        for fac in FACTORS:
            boot_cols[f'boot_mean_log2FC_{fac}'].append(float(r.loc[f_in[fac], 'log2FoldChange'].mean()))
    except Exception as e:
        print(f"boot fail replicate {b}: {e}", flush=True)
    if (b + 1) % 25 == 0:
        print(f"bootstrap {b+1}/{B} done", flush=True)

ci_rows = []
for fac in FACTORS:
    boot = np.array(boot_cols[f'boot_mean_log2FC_{fac}'])
    lo, hi = np.percentile(boot, 2.5), np.percentile(boot, 97.5)
    ci_rows.append({'gene_set': fac, 'B': len(boot), 'ci95_low': lo, 'ci95_high': hi,
                    'boot_mean': boot.mean()})
    print(f"{fac} bootstrap CI95: [{lo:.3f}, {hi:.3f}] (B={len(boot)})", flush=True)

pd.DataFrame(boot_cols).to_csv(os.path.join(RES, "f3_bootstrap200_v3.csv"), index=False)
pd.DataFrame(ci_rows).to_csv(os.path.join(RES, "bootstrap_ci_summary_v3.csv"), index=False)
print("DONE", flush=True)
