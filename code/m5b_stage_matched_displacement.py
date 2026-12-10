#!/usr/bin/env python
"""M5b: Restricted (strictly stage-matched) OT displacement analysis (R2.3).

Reviewer 2 point: E4/E5 in the reference atlas (GSE168106) correspond to morula
stages, whereas the in vitro cells are 1- to 8-cell. Mapping 4C->E4, 8C->E5 is
therefore not stage-matched. This script restricts the displacement comparison
to strictly comparable stages only: 1-cell -> E2, 2-cell -> E3.

Outputs (data/processed/m5_stage_matched/):
  displacement_strict_stage_matched.csv   per-cell rows, strict stages only
  strict_stage_summary.csv                cell-level means, bootstrap 95% CI
  embryo_level_summary.csv                embryo-level aggregation
  test_statistics.csv                     permutation + bootstrap test stats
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

import numpy as np, pandas as pd, os

OUT = _arch_base('E:/Workbuddy/2026-07-27-11-58-27/data/processed')
DEST = f'{OUT}/m5_stage_matched'
os.makedirs(DEST, exist_ok=True)
rng = np.random.default_rng(42)

disp = pd.read_csv(f'{OUT}/m5_ot_displacement.csv')
meta = pd.read_csv(f'{OUT}/m2_metadata_with_gse164812.csv', index_col=0)

# attach embryo identity for IVF/PA cells from the cell name
# BUGFIX (audit 2026-12-03): the old embryo_of() matched len(parts)==2 for ALL
# IVF/PA names (e.g. 'IVF 2-cell-1-1'.split() == ['IVF','2-cell-1-1']), so every
# blastomere was treated as an independent embryo -> cell-level pseudoreplication.
# Correct parsing: the stage token is '1-cell-3' (embryo 3, no blastomere suffix)
# or '2-cell-1-2' (stage '2-cell', embryo 1, blastomere 2).
def embryo_of(cell):
    cond, tok = str(cell).split()
    c = tok.split('-')                       # e.g. ['2-cell','1','2'] or ['1-cell','3']
    stage = c[0]
    emb = c[2] if len(c) >= 3 else c[1]      # embryo number
    return f'{cond}_{stage}_emb{emb}'        # key keeps condition+stage: E2/E3 embryos are distinct

# in_vivo donor recovery (audit fix): m5_waddington_ot.py labelled in_vivo cells
# f'{stage}_{i}' where i is the row order of in_vivo cells of that stage in the
# metadata; donor is the finest available clustering unit for the atlas.
meta_vivo = meta[(meta['condition'] == 'in_vivo') & meta['stage'].isin(['E2', 'E3'])]
vivo_order = {s: meta_vivo[meta_vivo['stage'] == s] for s in ['E2', 'E3']}

def label_row(row):
    cell = row['cell']
    if str(cell).split()[0] in ('IVF', 'PA'):
        return embryo_of(cell)
    s = row['ref_stage']
    i = int(str(cell).split('_')[1])
    return f'in_vivo_{vivo_order[s].loc[vivo_order[s].index[i], "donor"]}'   # donor id as cluster unit

strict = disp[disp['ref_stage'].isin(['E2','E3'])].copy()
strict['embryo'] = strict.apply(label_row, axis=1)
strict.to_csv(f'{DEST}/displacement_strict_stage_matched.csv', index=False)

def boot_ci(vals, n=10000, clusters=None):
    """Bootstrap 95% CI. If clusters (embryo labels) given, resample CLUSTERS
    (audit fix: cell-level resampling understates CI width under clustering)."""
    vals = np.asarray(vals, float); m = len(vals)
    if m < 2: return (np.nan, np.nan)
    if clusters is not None:
        uniq = pd.unique(pd.Series(clusters))
        if len(uniq) < 2: return (np.nan, np.nan)
        arr = np.asarray(vals)
        idx_map = [arr[np.asarray(clusters) == u] for u in uniq]
        means = np.empty(n)
        for b in range(n):
            pick = rng.integers(0, len(uniq), size=len(uniq))
            means[b] = np.concatenate([idx_map[j] for j in pick]).mean()
        return (np.percentile(means, 2.5), np.percentile(means, 97.5))
    idx = rng.integers(0, m, size=(n, m))
    means = vals[idx].mean(axis=1)
    return (np.percentile(means, 2.5), np.percentile(means, 97.5))

rows = []
for cond in ['in_vivo','IVF','PA']:
    for ref in ['E2','E3']:
        sub = strict[(strict['condition']==cond) & (strict['ref_stage']==ref)]
        v = sub['displacement'].values
        lo, hi = boot_ci(v, clusters=sub['embryo'].values)
        rows.append({'condition':cond,'ref_stage':ref,'n_cells':len(v),
                     'n_embryos_or_donors':sub['embryo'].nunique(),
                     'mean':v.mean(),'sd':v.std(ddof=1),
                     'boot95_lo':lo,'boot95_hi':hi})
cell_sum = pd.DataFrame(rows)
cell_sum.to_csv(f'{DEST}/strict_stage_summary.csv', index=False)

# ---- embryo-level aggregation ----
er = []
for cond in ['IVF','PA']:
    for ref in ['E2','E3']:
        sub = strict[(strict['condition']==cond) & (strict['ref_stage']==ref)]
        e = sub.groupby('embryo')['displacement'].mean()
        er.append({'condition':cond,'ref_stage':ref,'n_embryos':len(e),
                   'mean':e.mean(),'sd':e.std(ddof=1)})
emb = pd.DataFrame(er)
emb.to_csv(f'{DEST}/embryo_level_summary.csv', index=False)
print(emb.round(4).to_string())

# ---- permutation test: IVF vs PA, strict stages pooled (embryo-level) ----
def perm_test(a, b, n_perm=10000):
    a, b = np.asarray(a,float), np.asarray(b,float)
    obs = a.mean() - b.mean()
    pool = np.concatenate([a, b]); n = len(a)
    cnt = 0
    for _ in range(n_perm):
        perm = rng.permutation(pool)
        if abs(perm[:n].mean() - perm[n:].mean()) >= abs(obs):
            cnt += 1
    return obs, (1+cnt)/(1+n_perm)

res = []
# NOTE (audit fix): all comparisons are embryo/donor-level only. The previous
# cell-level rows were removed: with 1-2 blastomeres per embryo they were
# pseudoreplicated. Enumerate the exact permutation space where feasible.
from itertools import combinations
def perm_test_exact(a, b):
    a, b = np.asarray(a,float), np.asarray(b,float)
    obs = a.mean() - b.mean()
    pool = np.concatenate([a, b]); n = len(a)
    idxs = list(range(len(pool)))
    cnt = total = 0
    for comb in combinations(idxs, n):
        rest = [i for i in idxs if i not in comb]
        d = pool[list(comb)].mean() - pool[rest].mean()
        total += 1
        if abs(d) >= abs(obs) - 1e-12: cnt += 1
    return obs, cnt/total

# embryo level pooled E2+E3
ivf_e = strict[strict['condition']=='IVF'].groupby('embryo')['displacement'].mean().values
pa_e  = strict[strict['condition']=='PA'].groupby('embryo')['displacement'].mean().values
obs, p = perm_test_exact(ivf_e, pa_e)
res.append({'comparison':'IVF vs PA (embryos, E2+E3)','obs_diff':obs,'perm_p':p,
            'n_ivf':len(ivf_e),'n_pa':len(pa_e)})
# per stage embryo level (exact enumeration)
for ref in ['E2','E3']:
    ivf_er = strict[(strict['condition']=='IVF')&(strict['ref_stage']==ref)].groupby('embryo')['displacement'].mean().values
    pa_er  = strict[(strict['condition']=='PA')&(strict['ref_stage']==ref)].groupby('embryo')['displacement'].mean().values
    obs, p = perm_test_exact(ivf_er, pa_er)
    res.append({'comparison':f'IVF vs PA (embryos, {ref})','obs_diff':obs,'perm_p':p,
                'n_ivf':len(ivf_er),'n_pa':len(pa_er)})
# vs in_vivo at donor level (finest clustering unit available in the atlas;
# donor contains multiple embryos -> conservative)
for cond in ['IVF','PA']:
    cond_e = strict[strict['condition']==cond].groupby('embryo')['displacement'].mean().values
    vivo_d = strict[strict['condition']=='in_vivo'].groupby('embryo')['displacement'].mean().values
    obs, p = perm_test(cond_e, vivo_d)
    res.append({'comparison':f'{cond} vs in_vivo (embryos vs donors, E2+E3)','obs_diff':obs,'perm_p':p,
                'n_ivf':len(cond_e),'n_pa':len(vivo_d)})
tests = pd.DataFrame(res)
tests.to_csv(f'{DEST}/test_statistics.csv', index=False)
print(tests.round(5).to_string())

# ---- also report the excluded (non-matched) mappings for transparency ----
excl = disp[disp['ref_stage'].isin(['E4','E5']) & (disp['condition']!='in_vivo')]
excl_g = excl.groupby(['condition','ref_stage'])['displacement'].agg(['mean','count']).round(3)
print('\nExcluded non-stage-matched mappings (for transparency):')
print(excl_g.to_string())
excl_g.reset_index().to_csv(f'{DEST}/excluded_E4_E5_mappings.csv', index=False)
print('\nSaved outputs to', DEST)
