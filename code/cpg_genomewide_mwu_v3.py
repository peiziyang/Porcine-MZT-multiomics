#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Genome-wide background MWU test for promoter CpG counts (manuscript P = 0.0022; computed two-sided P = 0.0021764).

Manuscript claim (Results, CpG reanalysis section):
  "genome-wide genes had a median of 31.5 informative promoter CpGs per gene
   (IQR 11-84; Fig. 8A; Table S8)" and "Counts were higher than the
   genome-wide background (P = 0.0022)".

cpg_v3_recompute.py only computes F1 vs the GV-expression-restricted
background (mwu_p = 0.8374); the genome-wide MWU was NOT computed there.
This script computes the missing test from stored per-gene statistics:

  F1 set  : Table_S1_cpg_stats_v3.csv (43 v3-F1 genes with promoter CpG data)
  Genome  : per_gene_cpg_stats.csv (all genes, n = 34,151), column
            mean_promoter_ncpg (>= 1 mapped read)

Outputs (all new files, nothing overwritten):
  data/processed/m4_mofa/cpg_genomewide_mwu_v3.csv
  data/processed/m4_mofa/cpg_genomewide_mwu_v3.json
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

import json, os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = _arch_base('E:/Workbuddy/2026-07-27-11-58-27/data')
MF = os.path.join(ROOT, 'processed', 'm4_mofa')

f1 = pd.read_csv(os.path.join(MF, 'Table_S1_cpg_stats_v3.csv'))
pg = pd.read_csv(os.path.join(MF, 'per_gene_cpg_stats.csv'))

f1_genes = f1['gene_name'].astype(str).tolist()
f1_vals = pg.loc[pg['gene_name'].isin(f1_genes), 'mean_promoter_ncpg'].to_numpy()
gw_vals = pg['mean_promoter_ncpg'].to_numpy()

assert len(f1_genes) == 43, f'expected 43 F1 genes, got {len(f1_genes)}'
assert len(f1_vals) == 43, f'F1 genes matched in per-gene table: {len(f1_vals)}'

u2, p_two = mannwhitneyu(f1_vals, gw_vals, alternative='two-sided')
u1, p_greater = mannwhitneyu(f1_vals, gw_vals, alternative='greater')

res = {
    'test': 'Mann-Whitney U, F1 v3 genes (n=43, Table_S1_cpg_stats_v3.csv) vs '
            'genome-wide background (per_gene_cpg_stats.csv, n=%d)' % len(gw_vals),
    'n_f1': int(len(f1_vals)),
    'n_genome': int(len(gw_vals)),
    'f1_median': float(np.median(f1_vals)),
    'f1_q1': float(np.quantile(f1_vals, 0.25)),
    'f1_q3': float(np.quantile(f1_vals, 0.75)),
    'genome_median': float(np.median(gw_vals)),
    'genome_q1': float(np.quantile(gw_vals, 0.25)),
    'genome_q3': float(np.quantile(gw_vals, 0.75)),
    'U_two_sided': float(u2),
    'P_two_sided': float(p_two),
    'P_one_sided_greater': float(p_greater),
    'manuscript_value_0.0022_matches': bool(abs(p_two - 0.0022) < 5e-4),
    'script': 'scripts/cpg_genomewide_mwu_v3.py',
    'inputs': ['processed/m4_mofa/Table_S1_cpg_stats_v3.csv',
               'processed/m4_mofa/per_gene_cpg_stats.csv'],
}
print(json.dumps(res, indent=2))

pd.DataFrame([res]).to_csv(os.path.join(MF, 'cpg_genomewide_mwu_v3.csv'), index=False)
with open(os.path.join(MF, 'cpg_genomewide_mwu_v3.json'), 'w') as fh:
    json.dump(res, fh, indent=2)
print('[saved] cpg_genomewide_mwu_v3.csv / .json')
