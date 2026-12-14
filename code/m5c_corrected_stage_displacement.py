#!/usr/bin/env python
"""M5c: displacement comparison with the corrected atlas stage encoding (R2.3).

Why this file exists
--------------------
M5/M5b mapped the in vitro stages onto the atlas with
    1C -> E2, 2C -> E3, 4C -> E4, 8C -> E5
which is one stage too late. The atlas encoding (GSE168106; Zhi et al. 2022,
Cell Res) is
    oocyte = E0, zygote = E1, 2-cell = E2, 4-cell = E3, 8-cell = E3,
    early morula = E4, late morula = E5
so the correct equivalence is
    1C -> E1, 2C -> E2, 4C -> E3, 8C -> E3
and E4/E5 (morula) are not cleavage-stage equivalents at all. Under this
encoding every in vitro stage has a same-stage atlas reference, so the
comparison is stage-matched by construction and the earlier concession that it
was "not strictly stage-matched" no longer applies.

M5b restricted the comparison to 1C/2C because 4C/8C had been pushed onto
morula. That restriction was an artefact of the wrong table; here all four
stages are used, with 4C and 8C sharing the E3 reference.

Both the per-cell values and the tests are regenerated from the corrected
M5 output; nothing is reused from M5b.

Outputs (data/processed/m5_stage_corrected/):
  displacement_corrected_stage_matched.csv  per-cell rows, corrected mapping
  stage_summary.csv                         cell-level means, cluster bootstrap CI
  embryo_level_summary.csv                  embryo-level aggregation
  test_statistics.csv                       permutation tests (embryo/donor level)
  excluded_E4_E5_mappings.csv               what is no longer used, for transparency
"""

# --- archive portability ---------------------------------------------------
def _arch_base(p):
    import os as _o
    p = str(p)
    if _o.path.exists(p):
        return p
    _archive = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__)))
    _marker = "2026-07-27-11-58-27"
    if _marker in p:
        rel = p.split(_marker, 1)[1].lstrip("/\\").replace("\\", "/")
        if rel == "data" or rel.startswith("data/"):
            rel = rel[4:].lstrip("/")
        return _o.path.join(_archive, rel) if rel else _archive
    return p
# ---------------------------------------------------------------------------

import os
import numpy as np
import pandas as pd

OUT = _arch_base('E:/Workbuddy/2026-07-27-11-58-27/data/processed')
DEST = f'{OUT}/m5_stage_corrected'
os.makedirs(DEST, exist_ok=True)
rng = np.random.default_rng(42)

disp = pd.read_csv(f'{OUT}/m5_ot_displacement.csv')
meta = pd.read_csv(f'{OUT}/m2_metadata_with_gse164812.csv', index_col=0)

VIVO_REFS = ['E1', 'E2', 'E3']
VITRO_STAGES = ['1C', '2C', '4C', '8C']
STAGE_MAP = {'1C': 'E1', '2C': 'E2', '4C': 'E3', '8C': 'E3'}


def embryo_of(cell):
    """'IVF 2-cell-1-2' -> IVF_2-cell_emb1 ; 'IVF 1-cell-3' -> IVF_1-cell_emb3.

    One-cell samples are single embryos, so the trailing index is the embryo.
    """
    cond, tok = str(cell).split()
    c = tok.split('-')
    stage = c[0]
    emb = c[2] if len(c) >= 3 else c[1]
    return f'{cond}_{stage}_emb{emb}'


# in_vivo cells were labelled f'{stage}_{i}' by row order within that stage;
# recover donor identity (finest clustering unit available in the atlas).
vivo_order = {s: meta[(meta['condition'] == 'in_vivo') & (meta['stage'] == s)]
              for s in VIVO_REFS}


def label_row(row):
    cell = row['cell']
    if str(cell).split()[0] in ('IVF', 'PA'):
        return embryo_of(cell)
    s = row['ref_stage']
    i = int(str(cell).split('_')[1])
    tab = vivo_order[s]
    return f'in_vivo_{tab.loc[tab.index[i], "donor"]}'


keep_mask = (disp['condition'] == 'in_vivo') | disp['stage'].isin(VITRO_STAGES)
keep = disp[keep_mask]
assert (keep['ref_stage'] == keep['stage'].map(lambda s: STAGE_MAP.get(s, s))).all(), \
    'displacement file is not on the corrected stage map; rerun m5_waddington_ot.py first'

strict = keep.copy()
strict['embryo'] = strict.apply(label_row, axis=1)
strict.to_csv(f'{DEST}/displacement_corrected_stage_matched.csv', index=False)


def boot_ci(vals, clusters, n=10000):
    """Cluster bootstrap 95% CI (resample embryos/donors, not cells)."""
    vals = np.asarray(vals, float)
    uniq = pd.unique(pd.Series(clusters))
    if len(uniq) < 2:
        return (np.nan, np.nan)
    idx_map = [vals[np.asarray(clusters) == u] for u in uniq]
    means = np.empty(n)
    for b in range(n):
        pick = rng.integers(0, len(uniq), size=len(uniq))
        means[b] = np.concatenate([idx_map[j] for j in pick]).mean()
    return (float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5)))


rows = []
for cond in ['in_vivo', 'IVF', 'PA']:
    for ref in VIVO_REFS:
        sub = strict[(strict['condition'] == cond) & (strict['ref_stage'] == ref)]
        v = sub['displacement'].values
        lo, hi = boot_ci(v, sub['embryo'].values)
        rows.append({'condition': cond, 'ref_stage': ref, 'n_cells': len(v),
                     'n_embryos_or_donors': sub['embryo'].nunique(),
                     'mean': v.mean(), 'sd': v.std(ddof=1),
                     'boot95_lo': lo, 'boot95_hi': hi})
pd.DataFrame(rows).to_csv(f'{DEST}/stage_summary.csv', index=False)

# in vitro stages kept separate so the figure and the text can quote them
rows = []
for cond in ['IVF', 'PA']:
    for st in VITRO_STAGES:
        sub = strict[(strict['condition'] == cond) & (strict['stage'] == st)]
        v = sub['displacement'].values
        lo, hi = boot_ci(v, sub['embryo'].values)
        rows.append({'condition': cond, 'stage': st, 'ref_stage': STAGE_MAP[st],
                     'n_cells': len(v), 'n_embryos': sub['embryo'].nunique(),
                     'mean': v.mean(), 'sd': v.std(ddof=1),
                     'boot95_lo': lo, 'boot95_hi': hi})
per_stage = pd.DataFrame(rows)

er = []
for cond in ['IVF', 'PA']:
    for st in VITRO_STAGES:
        sub = strict[(strict['condition'] == cond) & (strict['stage'] == st)]
        e = sub.groupby('embryo')['displacement'].mean()
        er.append({'condition': cond, 'stage': st, 'ref_stage': STAGE_MAP[st],
                   'n_embryos': len(e), 'mean': e.mean(),
                   'sd': e.std(ddof=1) if len(e) > 1 else np.nan})
emb = pd.DataFrame(er)
emb.to_csv(f'{DEST}/embryo_level_summary.csv', index=False)
print(per_stage.round(3).to_string(index=False))
print()
print(emb.round(3).to_string(index=False))

# ---- pooled condition means (cell level, corrected matched stages) ----
pooled = strict.groupby('condition')['displacement'].agg(['mean', 'std', 'count']).round(3)
print('\nPooled over corrected stage-matched set (E1-E3):')
print(pooled.to_string())

from itertools import combinations


def perm_test_exact(a, b):
    """Two-sided exact permutation over the whole space of label assignments."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = a.mean() - b.mean()
    pool = np.concatenate([a, b])
    n = len(a)
    idxs = list(range(len(pool)))
    cnt = total = 0
    for comb in combinations(idxs, n):
        rest = [i for i in idxs if i not in comb]
        d = pool[list(comb)].mean() - pool[rest].mean()
        total += 1
        if abs(d) >= abs(obs) - 1e-12:
            cnt += 1
    return obs, cnt / total


def perm_test_mc(a, b, n_perm=10000):
    """Monte-Carlo permutation (used only for embryo-vs-donor comparisons)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = a.mean() - b.mean()
    pool = np.concatenate([a, b])
    n = len(a)
    cnt = 0
    for _ in range(n_perm):
        perm = rng.permutation(pool)
        if abs(perm[:n].mean() - perm[n:].mean()) >= abs(obs):
            cnt += 1
    return obs, (1 + cnt) / (1 + n_perm)


res = []
ivf_e = strict[strict['condition'] == 'IVF'].groupby('embryo')['displacement'].mean().values
pa_e = strict[strict['condition'] == 'PA'].groupby('embryo')['displacement'].mean().values
obs, p = perm_test_exact(ivf_e, pa_e)
res.append({'comparison': 'IVF vs PA (embryos, all four matched stages)',
            'obs_diff': obs, 'perm_p': p, 'n_ivf': len(ivf_e), 'n_pa': len(pa_e)})

for st in VITRO_STAGES:
    a = strict[(strict['condition'] == 'IVF') & (strict['stage'] == st)].groupby('embryo')['displacement'].mean().values
    b = strict[(strict['condition'] == 'PA') & (strict['stage'] == st)].groupby('embryo')['displacement'].mean().values
    if len(a) >= 2 and len(b) >= 2:
        obs, p = perm_test_exact(a, b)
    else:
        obs, p = a.mean() - b.mean(), np.nan
    res.append({'comparison': f'IVF vs PA (embryos, {st} vs {STAGE_MAP[st]})',
                'obs_diff': obs, 'perm_p': p, 'n_ivf': len(a), 'n_pa': len(b)})

for cond in ['IVF', 'PA']:
    cond_e = strict[strict['condition'] == cond].groupby('embryo')['displacement'].mean().values
    vivo_d = strict[strict['condition'] == 'in_vivo'].groupby('embryo')['displacement'].mean().values
    obs, p = perm_test_mc(cond_e, vivo_d)
    res.append({'comparison': f'{cond} vs in_vivo (embryos vs donors, all four matched stages)',
                'obs_diff': obs, 'perm_p': p, 'n_ivf': len(cond_e), 'n_pa': len(vivo_d)})

tests = pd.DataFrame(res)
tests.to_csv(f'{DEST}/test_statistics.csv', index=False)
print('\nTests (embryo/donor level):')
print(tests.round(5).to_string(index=False))

# ---- transparency: what the incorrect mapping used to add ----
old_ref = pd.read_csv(f'{OUT}/_bak_passZ11B/m5_ot_displacement.csv')
excl = old_ref[(old_ref['condition'] != 'in_vivo') & old_ref['ref_stage'].isin(['E4', 'E5'])]
excl.groupby(['condition', 'stage', 'ref_stage'])['displacement'].agg(['mean', 'count']).round(3) \
    .reset_index().to_csv(f'{DEST}/excluded_E4_E5_mappings.csv', index=False)
print('\nOld (incorrect) E4/E5 mappings, retained for transparency:')
print(excl.groupby(['condition', 'stage', 'ref_stage'])['displacement'].agg(['mean', 'count']).round(3).to_string())
print('\nSaved outputs to', DEST)
