# -*- coding: utf-8 -*-
"""Derive embryo_level_summary_v3.csv from the stored embryo-level outputs.

Reads two stored result files and writes one summary table carrying the
point estimate, the 200-replicate bootstrap confidence interval, the
empirical P from the 10,000 permutations, and the Benjamini-Hochberg
adjustment across the four gene sets.

The BH column is the only value not stored upstream, which is why this
script exists: every P value printed in the manuscript must be traceable
to either a stored file or a re-runnable script.

Inputs (same directory):
    geneset_test_embryo_pseudobulk_nbglm_v3.csv
    bootstrap_ci_summary_nbglm_v3.csv

Output:
    embryo_level_summary_v3.csv

Usage:  python make_embryo_level_summary.py [--check]
        --check re-derives into memory and compares against the stored
        file instead of overwriting it.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# The two upstream tables live next to this script in the original working
# layout, but the script ships in code/ inside the archive. Accept either, so
# the archived copy runs without editing, and point the output at whichever
# directory actually holds the inputs.
_CANDIDATES = [
    HERE,
    os.path.join(os.path.dirname(HERE), 'processed', 'm4_mofa', 'geneset_test',
                 'embryo_pseudobulk_deseq2_v3'),
]
DATA = next((d for d in _CANDIDATES
             if os.path.exists(os.path.join(d, 'geneset_test_embryo_pseudobulk_nbglm_v3.csv'))),
            HERE)
TEST = os.path.join(DATA, 'geneset_test_embryo_pseudobulk_nbglm_v3.csv')
CI = os.path.join(DATA, 'bootstrap_ci_summary_nbglm_v3.csv')
OUT = os.path.join(DATA, 'embryo_level_summary_v3.csv')

COLUMNS = ['gene_set', 'mapped_n', 'mean_log2fc', 'ci_low', 'ci_high',
           'empirical_p', 'bh_adj_p', 'p_is_floor', 'n_valid_perm', 'n_perm',
           'seed']


def bh_adjust(p):
    """Benjamini-Hochberg adjusted P values, monotone from the largest P."""
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    running = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        running = min(running, p[idx] * n / (rank + 1))
        q[idx] = running
    return q


def build():
    test = pd.read_csv(TEST)
    ci = pd.read_csv(CI)

    missing = set(test.gene_set) ^ set(ci.gene_set)
    if missing:
        raise SystemExit('gene sets differ between inputs: %s' % sorted(missing))

    m = test.merge(ci, on='gene_set', how='left', validate='one_to_one')
    m = m.rename(columns={'obs_mean_log2FC_embryoPseudo': 'mean_log2fc',
                          'ci95_low': 'ci_low',
                          'ci95_high': 'ci_high'})
    m['bh_adj_p'] = bh_adjust(m['empirical_p'].values)
    # the permutation floor is the reciprocal of the replicate count; flag it so
    # the manuscript can write "< 0.0001" rather than an overstated exact value
    m['p_is_floor'] = m['empirical_p'] <= (1.0 / m['n_perm'].max()) * 1.0001

    m = m[COLUMNS]
    if m[['mean_log2fc', 'ci_low', 'ci_high', 'empirical_p', 'bh_adj_p']].isna().any().any():
        raise SystemExit('NaN in derived columns')
    if (m['bh_adj_p'] < m['empirical_p'] - 1e-12).any():
        raise SystemExit('BH adjustment is not monotone against raw P')
    return m


def main():
    m = build()
    if '--check' in sys.argv:
        stored = pd.read_csv(OUT).reset_index(drop=True)
        m = m.reset_index(drop=True)
        if list(stored.gene_set) != list(m.gene_set):
            raise SystemExit('gene-set order differs from stored file')
        # the stored table is written with six significant digits, so compare
        # numerically rather than by exact float equality
        bad = []
        for col in m.columns:
            a, b = stored[col].values, m[col].values
            if col in ('p_is_floor',):
                ok = (a == b).all()
            elif m[col].dtype.kind in 'if':
                ok = np.allclose(a.astype(float), b.astype(float), rtol=1e-5, atol=0)
            else:
                ok = (a == b).all()
            if not ok:
                bad.append(col)
        print(m.to_string(index=False))
        print()
        print('re-derivation matches stored file within 6 s.d.:', not bad)
        if bad:
            print('mismatched columns: %s' % bad)
            raise SystemExit(1)
        return
    m.to_csv(OUT, index=False, float_format='%.6g')
    print(m.to_string(index=False))
    print('\nwrote %s' % os.path.basename(OUT))


if __name__ == '__main__':
    main()
