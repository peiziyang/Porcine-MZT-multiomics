#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Recompute the CpG coverage analysis (Fig 8 / Table S1 / Table S8) with the
v3 F1 gene set (METH-view top-44 from Table S4_gene_set_membership_v3.csv).

Reuses stored per-gene statistics and NEVER re-parses / re-downloads CGmap:
  - per_gene_cpg_stats.csv : mean informative promoter CpGs per gene (>=1 read)
  - cpg_depth_raw.tsv      : per-gene n_cpg at >=1x / >=5x / >=10x (3 CGmaps)
  - rna_view_for_mofa.csv  : GV-oocyte expression
  - pig_genes.gtf.gz       : merged-exon gene length

Outputs are all *_v3 and never overwrite v2 artefacts.
"""
import os, re, gzip, json, warnings
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

warnings.filterwarnings('ignore')

ROOT = r'E:/Workbuddy/2026-07-27-11-58-27'
MF = os.path.join(ROOT, 'data', 'processed', 'm4_mofa')
TABLES = os.path.join(ROOT, 'manuscript', 'submission', 'tables')
TABLES_V3 = os.path.join(ROOT, 'manuscript', 'submission', 'tables_v3')
MATCH_V3 = os.path.join(MF, 'cpg_matched_analysis_v3')
os.makedirs(TABLES_V3, exist_ok=True)
os.makedirs(MATCH_V3, exist_ok=True)
# NOTE: original data/raw/pig_genes.gtf.gz was removed; the identical Ensembl
# release-113 annotation now lives in data/reference/ (withZGA/NCBI copies were
# created 2026-08-29, AFTER the v2 result on 2026-08-25, so they cannot be it).
GTF = os.path.join(ROOT, 'data', 'reference', 'Sus_scrofa.Sscrofa11.1.113.gtf.gz')


def iqr(s):
    return float(s.quantile(0.25)), float(s.quantile(0.75))


# ------------------------------------------------------------------ gene sets
gs = pd.read_csv(os.path.join(MF, 'geneset_test', 'Table_S4_gene_set_membership_v3.csv'))
f1_v3 = (gs[(gs['factor'] == 'F1') & (gs['view'] == 'METH')]
         .sort_values('rank')['gene'].astype(str).tolist())
print(f'[geneset] v3 F1/METH = {len(f1_v3)} genes', flush=True)

s1_v2 = pd.read_csv(os.path.join(TABLES, 'Table_S1_cpg_stats.csv'), skiprows=1)
f1_v2 = s1_v2['gene_name'].astype(str).tolist()
print(f'[geneset] v2 F1 (Table S1) = {len(f1_v2)} genes', flush=True)

# --------------------------------------------------------- stored CpG stats
pg0 = pd.read_csv(os.path.join(MF, 'per_gene_cpg_stats.csv'))
depth = pd.read_csv(os.path.join(MF, 'cpg_depth_raw.tsv'), sep='\t').set_index('gene')
print(f'[input] per_gene_cpg_stats={len(pg0)} rows; depth={len(depth)} genes', flush=True)

# ------------------------------------------------------------- gene length
print('[input] computing merged-exon gene length from GTF ...', flush=True)
gene_exons = {}
with gzip.open(GTF, 'rt') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        p = line.split('\t')
        if len(p) < 9 or p[2] != 'exon':
            continue
        m = re.search(r'gene_id "([^"]+)"', p[8])
        if not m:
            continue
        gene_exons.setdefault(m.group(1), []).append((int(p[3]), int(p[4])))


def merged_span(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    total, cur_s, cur_e = 0, intervals[0][0], intervals[0][1]
    for s, e in intervals[1:]:
        if s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    return total + cur_e - cur_s + 1


gene_len = {g: merged_span(ex) for g, ex in gene_exons.items()}
print(f'[input] {len(gene_len)} genes with length', flush=True)

# ------------------------------------------------------------ GV expression
rna = pd.read_csv(os.path.join(MF, 'rna_view_for_mofa.csv'), index_col=0)
gv_expr = rna.mean(axis=0)

pg = pg0.copy()
pg['gene_len'] = pg['gene_id'].map(gene_len)
pg['gv_expr'] = pg['gene_name'].map(gv_expr)
print(f'[input] {pg["gv_expr"].notna().sum()} genes with GV expression', flush=True)

s2e = {}
for name, eid in zip(pg['gene_name'], pg['gene_id']):
    s2e[name] = eid  # last wins, same as v2 script


# --------------------------------------------------------------- core metric
def compute(f1_symbols, n_perm, seed=42, legacy=False):
    pg2 = pg.copy()
    pg2['is_f1'] = pg2['gene_name'].isin(f1_symbols)
    f1_rows = pg2[pg2['is_f1']].copy()

    df = pg2.dropna(subset=['gene_len', 'gv_expr']).copy()
    df = df[df['gene_len'] > 0].copy()
    f1 = df[df['is_f1']]
    bg = df[~df['is_f1']]

    f1_med_all = float(f1_rows['mean_promoter_ncpg'].median())
    f1_q1, f1_q3 = iqr(f1_rows['mean_promoter_ncpg'])
    gw_med = float(pg0['mean_promoter_ncpg'].median())
    gw_q1, gw_q3 = iqr(pg0['mean_promoter_ncpg'])

    obs_med_f1 = float(f1['mean_promoter_ncpg'].median())
    obs_med_bg = float(bg['mean_promoter_ncpg'].median())
    u, p_obs = mannwhitneyu(f1['mean_promoter_ncpg'], bg['mean_promoter_ncpg'],
                            alternative='two-sided')

    df['expr_bin'] = pd.qcut(df['gv_expr'], 10, labels=False, duplicates='drop')
    df['len_bin'] = pd.qcut(df['gene_len'], 10, labels=False, duplicates='drop')
    f1 = df[df['is_f1']]
    bg = df[~df['is_f1']]

    rng = np.random.default_rng(seed)
    null = np.zeros(n_perm)
    if legacy:
        # bit-for-bit logic of cpg_matched_sensitivity.py (v2 reproduction)
        f1_iter = [r for _, r in f1.iterrows()]
        for i in range(n_perm):
            matched = []
            for row in f1_iter:
                pool = bg[(bg['expr_bin'] == row['expr_bin']) &
                          (bg['len_bin'] == row['len_bin'])]
                if len(pool) > 0:
                    matched.append(float(pool.sample(1, random_state=rng)
                                         .iloc[0]['mean_promoter_ncpg']))
            if len(matched) >= 20:
                null[i] = np.median(matched)
    else:
        # equivalent sampling, grouped for speed (10k permutations)
        bg_groups = {}
        for key, g in bg.groupby(['expr_bin', 'len_bin']):
            bg_groups[key] = g['mean_promoter_ncpg'].to_numpy()
        f1_bins = list(zip(f1['expr_bin'].to_numpy(), f1['len_bin'].to_numpy()))
        for i in range(n_perm):
            matched = []
            for eb, lb in f1_bins:
                arr = bg_groups.get((eb, lb))
                if arr is not None and len(arr):
                    matched.append(float(arr[rng.integers(len(arr))]))
            if len(matched) >= 20:
                null[i] = np.median(matched)

    matched_med = float(np.median(null))
    p_perm = float((np.sum(null >= obs_med_f1) + 1) / (n_perm + 1))

    df['cpg_density_kb'] = df['mean_promoter_ncpg'] / (df['gene_len'] / 1000.0)
    f1_d = df[df['is_f1']]['cpg_density_kb']
    bg_d = df[~df['is_f1']]['cpg_density_kb']
    u2, p_dens = mannwhitneyu(f1_d, bg_d, alternative='two-sided')

    r_expr, p_expr = spearmanr(df['gv_expr'], df['mean_promoter_ncpg'])
    r_len, p_len = spearmanr(df['gene_len'], df['mean_promoter_ncpg'])

    return dict(
        n_f1_symbols=len(f1_symbols),
        n_f1_with_cpg=int(len(f1_rows)),
        n_f1_in_matching=int(len(f1)),
        f1_median_all=f1_med_all, f1_q1_all=f1_q1, f1_q3_all=f1_q3,
        f1_min_all=float(f1_rows['mean_promoter_ncpg'].min()),
        f1_max_all=float(f1_rows['mean_promoter_ncpg'].max()),
        f1_min_gene=str(f1_rows.loc[f1_rows['mean_promoter_ncpg'].idxmin(), 'gene_name']),
        f1_max_gene=str(f1_rows.loc[f1_rows['mean_promoter_ncpg'].idxmax(), 'gene_name']),
        genome_median=gw_med, genome_q1=gw_q1, genome_q3=gw_q3, genome_n=int(len(pg0)),
        obs_med_f1=obs_med_f1, obs_med_bg=obs_med_bg, mwu_p=float(p_obs),
        matched_bg_median=matched_med, perm_p=p_perm, n_perm=n_perm, seed=seed,
        f1_density=float(f1_d.median()), bg_density=float(bg_d.median()),
        density_mwu_p=float(p_dens),
        corr_expr_rho=float(r_expr), corr_expr_p=float(p_expr),
        corr_len_rho=float(r_len), corr_len_p=float(p_len),
    ), null, f1_rows


# ------------------------------------------------------- step 1: reproduce v2
print('\n=== v2 reproduction check (1000 perms, legacy sampling, seed=42) ===', flush=True)
m2, null2, _ = compute(f1_v2, 1000, seed=42, legacy=True)
print(f'  F1 median           = {m2["f1_median_all"]:.2f} (target 102.02)', flush=True)
print(f'  genome median       = {m2["genome_median"]:.2f} (target 31.5)', flush=True)
print(f'  GV bg median        = {m2["obs_med_bg"]:.2f} (target 69.69)', flush=True)
print(f'  MWU P               = {m2["mwu_p"]:.4f} (target 0.11)', flush=True)
print(f'  matched bg median   = {m2["matched_bg_median"]:.2f} (target 70.11)', flush=True)
print(f'  perm P              = {m2["perm_p"]:.5f} (target 0.014985)', flush=True)
print(f'  density F1 vs bg    = {m2["f1_density"]:.2f} vs {m2["bg_density"]:.2f} '
      f'(target 28.92 vs 17.17)', flush=True)
print(f'  density MWU P       = {m2["density_mwu_p"]:.5f} (target 0.00710)', flush=True)

# ------------------------------------------------------- step 2: v3 numbers
print('\n=== v3 computation (10000 perms, seed=42) ===', flush=True)
m3, null3, f1_rows_v3 = compute(f1_v3, 10000, seed=42, legacy=False)
for k in ['n_f1_symbols', 'n_f1_with_cpg', 'n_f1_in_matching', 'f1_median_all',
          'f1_q1_all', 'f1_q3_all', 'genome_median', 'obs_med_bg', 'mwu_p',
          'matched_bg_median', 'perm_p', 'f1_density', 'bg_density', 'density_mwu_p']:
    print(f'  {k:22s} = {m3[k]}', flush=True)

# depth thresholds for v3 F1
depth_rows = []
for _, row in f1_rows_v3.iterrows():
    eid, name = row['gene_id'], row['gene_name']
    if eid in depth.index:
        d = depth.loc[eid]
        n1, n5, n10 = int(d['n_cpg_1x']), int(d['n_cpg_5x']), int(d['n_cpg_10x'])
    else:
        n1 = n5 = n10 = 0
    depth_rows.append(dict(gene_name=name, gene_id=eid,
                           mean_informative_CpGs_per_gene_1x=float(row['mean_promoter_ncpg']),
                           samples_with_data=int(row['samples_with_data']),
                           n_cpg_1x=n1, n_cpg_5x=n5, n_cpg_10x=n10,
                           frac_5x=(n5 / n1 if n1 else 0.0),
                           frac_10x=(n10 / n1 if n1 else 0.0)))
s1_v3 = pd.DataFrame(depth_rows)

sum1 = int(s1_v3['n_cpg_1x'].sum())
sum5 = int(s1_v3['n_cpg_5x'].sum())
sum10 = int(s1_v3['n_cpg_10x'].sum())
n_genes = len(s1_v3)
depth_stats = dict(
    n_genes=n_genes,
    sum_1x=sum1, sum_5x=sum5, sum_10x=sum10,
    ret_5x=sum5 / sum1 if sum1 else 0.0,
    ret_10x=sum10 / sum1 if sum1 else 0.0,
    mean_5x=sum5 / n_genes if n_genes else 0.0,
    mean_10x=sum10 / n_genes if n_genes else 0.0,
    n_genes_le5=int((s1_v3['n_cpg_5x'] <= 5).sum()),
)
print(f'  depth: 1x={sum1} 5x={sum5} 10x={sum10}; '
      f'ret5={depth_stats["ret_5x"]:.3f} ret10={depth_stats["ret_10x"]:.3f}', flush=True)

# ------------------------------------------------------------- save tables
header_s1 = 'Table S1 (v3): Promoter CpG statistics, F1/METH top44\n'
s1_v3.to_csv(os.path.join(TABLES_V3, 'Table_S1_cpg_stats_v3.csv'), index=False)
with open(os.path.join(TABLES_V3, 'Table_S1_cpg_stats_v3.csv'), 'r+', encoding='utf-8') as f:
    body = f.read()
    f.seek(0)
    f.write(header_s1 + body)
s1_v3.to_csv(os.path.join(MF, 'Table_S1_cpg_stats_v3.csv'), index=False)

s8_rows = [
    ('Informative promoter CpGs per gene (>=1 mapped read), F1 genes, median (IQR)',
     f'{m3["f1_median_all"]:.1f} ({m3["f1_q1_all"]:.1f}-{m3["f1_q3_all"]:.1f})',
     'Table S1_v3'),
    ('Genome-wide background, median (IQR)',
     f'{m3["genome_median"]:.1f} ({m3["genome_q1"]:.1f}-{m3["genome_q3"]:.1f})',
     f'per_gene_cpg_stats.csv (n = {m3["genome_n"]:,})'),
    ('GV-oocyte-expressed background, median', f'{m3["obs_med_bg"]:.1f}',
     'cpg_matched_sensitivity_v3.csv'),
    ('Expression-/gene-length-matched background, median', f'{m3["matched_bg_median"]:.1f}',
     'cpg_matched_sensitivity_v3.csv'),
    ('Mann-Whitney U P (F1 vs GV-expressed background, absolute counts)',
     f'{m3["mwu_p"]:.3g}', 'cpg_v3_recompute.py output'),
    ('Expression- and length-matched permutation P',
     f'{m3["perm_p"]:.4f}',
     f'{m3["n_perm"]:,} permutations; seed={m3["seed"]}'),
    ('Promoter CpG density (informative CpGs per kb of merged exon length), F1 vs GV-expressed background',
     f'{m3["f1_density"]:.1f} vs {m3["bg_density"]:.1f}',
     f'Mann-Whitney U P = {m3["density_mwu_p"]:.3g}; cpg_matched_sensitivity_v3.csv'),
    ('Informative CpGs retained at >=5 mapped reads (all F1 genes)',
     f'{sum5}/{sum1} ({depth_stats["ret_5x"]*100:.1f}%); mean {depth_stats["mean_5x"]:.1f} per gene; '
     f'{depth_stats["n_genes_le5"]} of {n_genes} genes had <=5',
     'Table S1_v3 (n_cpg_5x)'),
    ('Informative CpGs retained at >=10 mapped reads (all F1 genes)',
     f'{sum10}/{sum1} ({depth_stats["ret_10x"]*100:.1f}%); mean {depth_stats["mean_10x"]:.1f} per gene',
     'Table S1_v3 (n_cpg_10x)'),
    ('Median F1 gene detected across CGmap files', f'{n_genes} of {len(f1_v3)} genes',
     'Table S1_v3 (samples_with_data)'),
    ('F1 gene informative CpG range',
     f'{m3["f1_min_all"]:.0f} ({m3["f1_min_gene"]}) to {m3["f1_max_all"]:.0f} ({m3["f1_max_gene"]})',
     'Table S1_v3'),
]
s8 = pd.DataFrame(s8_rows, columns=['metric', 'value', 'note'])
for path in [os.path.join(TABLES_V3, 'Table_S8_cpg_depth_summary_v3.csv'),
             os.path.join(MF, 'Table_S8_cpg_depth_summary_v3.csv')]:
    s8.to_csv(path, index=False)
with open(os.path.join(TABLES_V3, 'Table_S8_cpg_depth_summary_v3.csv'), 'r+', encoding='utf-8') as f:
    body = f.read()
    f.seek(0)
    f.write('Table S8 (v3): CpG depth & sensitivity summary\n' + body)

# matched sensitivity metrics csv
pd.DataFrame({
    'metric': ['F1_median_infoCpG', 'bg_median_infoCpG', 'matched_bg_median_infoCpG',
               'expr_len_matched_permP', 'F1_density_per_kb', 'bg_density_per_kb',
               'density_MWU_P', 'corr_expr_rho', 'corr_expr_P', 'corr_len_rho', 'corr_len_P'],
    'value': [m3['obs_med_f1'], m3['obs_med_bg'], m3['matched_bg_median'], m3['perm_p'],
              m3['f1_density'], m3['bg_density'], m3['density_mwu_p'],
              m3['corr_expr_rho'], m3['corr_expr_p'], m3['corr_len_rho'], m3['corr_len_p']],
}).to_csv(os.path.join(MATCH_V3, 'cpg_matched_sensitivity_v3.csv'), index=False)
np.save(os.path.join(MATCH_V3, 'matched_null_medians_v3.npy'), null3)

# ------------------------------------------------------------- anchor genes
anchors = ['DNMT1', 'ZP3', 'ZP4', 'GDF9', 'RARRES1', 'APP']
anchor_info = []
v3_set = set(f1_v3)
for g in anchors:
    # look up in the full stored per-gene table, irrespective of F1 membership,
    # so that old anchor genes still get their CpG counts reported
    prow = pg0[pg0['gene_name'] == g]
    if len(prow):
        r = prow.iloc[0]
        eid = str(r['gene_id'])
        dr = depth.loc[eid] if eid in depth.index else None
        anchor_info.append(dict(gene=g, in_v3_f1=g in v3_set, gene_id=eid,
                                mean_cpg=float(r['mean_promoter_ncpg']),
                                samples=int(r['samples_with_data']),
                                n_1x=int(dr['n_cpg_1x']) if dr is not None else None,
                                n_5x=int(dr['n_cpg_5x']) if dr is not None else None,
                                n_10x=int(dr['n_cpg_10x']) if dr is not None else None))
    else:
        anchor_info.append(dict(gene=g, in_v3_f1=g in v3_set, gene_id=None,
                                mean_cpg=None, samples=None,
                                n_1x=None, n_5x=None, n_10x=None))

# ------------------------------------------------------------------- JSON
out = dict(v2=m2, v3=m3, depth=depth_stats,
           v3_top5=f1_v3[:5], v3_top8=f1_v3[:8],
           v3_genes=f1_v3, anchors=anchor_info,
           files=[
               'manuscript/submission/tables_v3/Table_S1_cpg_stats_v3.csv',
               'manuscript/submission/tables_v3/Table_S8_cpg_depth_summary_v3.csv',
               'data/processed/m4_mofa/Table_S1_cpg_stats_v3.csv',
               'data/processed/m4_mofa/Table_S8_cpg_depth_summary_v3.csv',
               'data/processed/m4_mofa/cpg_matched_analysis_v3/cpg_matched_sensitivity_v3.csv',
               'data/processed/m4_mofa/cpg_matched_analysis_v3/matched_null_medians_v3.npy',
           ])
with open(os.path.join(MF, 'cpg_v3_metrics.json'), 'w', encoding='utf-8') as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print('\n[saved] cpg_v3_metrics.json and all _v3 tables', flush=True)
print('DONE', flush=True)
