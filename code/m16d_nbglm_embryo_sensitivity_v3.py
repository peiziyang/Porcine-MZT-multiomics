#!/usr/bin/env python
"""M16d v3: Embryo-level pseudobulk NB-GLM sensitivity analysis on v3 gene sets.

Derived from scripts/m16d_nbglm_embryo_sensitivity.py (v2 analysis).
Only change: gene sets are read from Table_S4_gene_set_membership_v3.csv,
where the four sets are F1/F2/F4/F6 (no F3). Bootstrap now runs for ALL four
factors. All other logic (median-of-ratios size factors, moment dispersion,
NB2 IRLS with bounds [-30,30], design ~ stage + condition, expression-matched
permutation N=10000 seed=42) is unchanged.

Output: data/processed/m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3/
"""
import os, glob, gzip, re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.optimize import minimize
from scipy.special import gammaln, digamma
from collections import defaultdict
import warnings
warnings.filterwarnings('ignore')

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

OUTDIR = _p("data", "processed", "salmon_out")
GTF = _p("data", "reference", "Sus_scrofa.Sscrofa11.1.113.withZGA.gtf.gz")
RES = _p("data", "processed", "m4_mofa", "geneset_test", "embryo_pseudobulk_deseq2_v3")
GS = _p("data", "processed", "m4_mofa", "geneset_test",
        "Table_S4_gene_set_membership_v3.csv")
FACTORS = ['F1', 'F2', 'F4', 'F6']
os.makedirs(RES, exist_ok=True)
rng = np.random.default_rng(42)
LN2 = np.log(2)

# ---------- gene-level counts from salmon (m15 logic) ----------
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
    g_series = pd.Series(q.index.map(tx2gene), index=q.index).dropna()
    all_counts[srr] = q.loc[g_series.index].groupby(g_series.values)['NumReads'].sum()
counts = pd.DataFrame(all_counts).fillna(0.0).round().astype('int64')
meta_raw = pd.read_csv(os.path.join(OUTDIR, "sra_metadata.tsv"), sep='\t')
meta = pd.DataFrame(index=meta_raw['run_accession'])
meta['condition'] = meta_raw['sample_title'].str.extract(r'^(IVF|PA)')[0].values
meta['stage'] = meta_raw['sample_title'].str.extract(r'(\d) cell')[0].values
counts = counts[meta.index]
print("gene-level counts:", counts.shape, flush=True)

# ---------- SRR -> embryo mapping (correlation with author FPKM columns) ----------
with gzip.open(_p("data/GSE164812/GSE164812_gene_FPKM_matrix.txt.gz"), 'rt') as f:
    fpm = pd.read_csv(f, sep='\t', index_col=0)
fpm = fpm[[c for c in fpm.columns if str(c).split()[0] in ('IVF', 'PA')]]
shared = [g for g in fpm.index if g in counts.index]
sc = np.log2(counts.loc[shared] + 1)
sf_log = np.log2(fpm.loc[shared] + 1)
best, best_r = {}, {}
for s in sc.columns:
    rs = {c: spearmanr(sc[s], sf_log[c]).statistic for c in sf_log.columns}
    cmax = max(rs, key=rs.get)
    best[s] = cmax; best_r[s] = rs[cmax]
assert len(set(best.values())) == len(best), "mapping not bijective"
print(f"SRR->embryo mapping: n={len(best)}, r in [{min(best_r.values()):.3f}, {max(best_r.values()):.3f}]", flush=True)
pd.DataFrame({'srr': list(best), 'embryo_column': list(best.values()),
              'spearman_r': list(best_r.values())}).to_csv(os.path.join(RES, "srr_to_embryo_mapping_nbglm_v3.csv"), index=False)

# ---------- pseudobulk (sum within embryo) ----------
def embryo_key(col):
    """'IVF 1-cell-1' -> 'IVF|1-cell-1' (embryo 1, one cell per 1-cell embryo)
       'IVF 2-cell-1-1' -> 'IVF|2-cell-1' (embryo 1, blastomere dropped)"""
    p = str(col).strip().split()
    c = p[1].split('-')
    embryo = c[2] if len(c) >= 3 else c[-1]
    return f'{p[0]}|{c[0]}-cell-{embryo}'

meta['embryo'] = meta.index.map(lambda s: embryo_key(best[s]))
pseudo = pd.DataFrame(index=counts.index)
for emb, grp in meta.groupby('embryo'):
    pseudo[emb] = counts[grp.index].sum(axis=1)
meta['stage'] = 'c' + meta['stage']
keep_genes = ((pseudo >= 10).sum(axis=1) >= 3)
counts_f = pseudo[keep_genes]
print("pseudobulk:", pseudo.shape, "-> filtered genes:", counts_f.shape[0], flush=True)
pseudo.to_csv(os.path.join(RES, "pseudobulk_counts_per_embryo_nbglm_v3.csv"))

# ---------- NB-GLM machinery ----------
def size_factors(counts_mat):
    """DESeq2 median-of-ratios: genes with any zero count are excluded."""
    vals = counts_mat.values.astype(float)
    with np.errstate(divide='ignore'):
        logv = np.log(vals)
    allpos = np.isfinite(logv).all(axis=1)
    if allpos.sum() < 2:
        return np.ones(vals.shape[1])
    geomean = np.exp(logv[allpos].mean(axis=1))
    sf = np.median(vals[allpos] / geomean[:, None], axis=0)
    sf = sf / sf.mean()
    return np.where(np.isfinite(sf) & (sf > 0), sf, 1.0)

def nb_fit(Y, X, sf, max_iter=200, tol=1e-8):
    """NB2 GLM via IRLS (bounded coefficients). Y genes x samples.
    beta columns: [intercept, stage2, stage4, stage8, condPA]."""
    G, N = Y.shape
    p = X.shape[1]
    off = np.log(sf)
    norm = Y / sf[None, :]
    m = norm.mean(axis=1)
    v = norm.var(axis=1, ddof=1)
    alpha = np.where(m > 0, (v - m) / np.maximum(m**2, 1e-9), 1.0)
    alpha = np.clip(alpha, 0.01, 10.0)
    beta = np.zeros((G, p))
    se = np.full((G, p), np.nan)
    Xa = np.asarray(X, float)
    RIDGE = 1e-8
    for i in range(G):
        y = Y[i].astype(float)
        a = alpha[i]
        ivf = Xa[:, -1] == 0
        pa = Xa[:, -1] == 1
        b = np.zeros(p)
        b[0] = np.log(y.mean() + 0.5)                    # mu starts near the data
        b[-1] = np.clip(np.log((y[pa].mean() + 0.5) / (y[ivf].mean() + 0.5)), -30, 30)
        A_inv = None

        def loglik(bb):
            # NB2 log-likelihood (to be MAXIMIZED). Acceptance requires an increase.
            mu = np.exp(np.clip(Xa @ bb + off, -20, 20))
            r = 1.0 / a
            return np.sum(gammaln(y + r) - gammaln(r) - gammaln(y + 1)
                          + r * np.log(r) + y * np.log(mu) - (y + r) * np.log(r + mu))

        f_cur = loglik(b)
        for _ in range(max_iter):
            eta = np.clip(Xa @ b + off, -20, 20)
            mu = np.exp(eta)
            W = mu / (1 + a * mu)
            W = np.maximum(W, 1e-10)
            z = (eta - off) + (y - mu) / mu
            A = Xa.T @ (Xa * W[:, None]) + RIDGE * np.eye(p)
            try:
                step = np.linalg.solve(A, Xa.T @ (W * z))
            except np.linalg.LinAlgError:
                break
            improved = False
            frac = 1.0
            for _h in range(25):
                b_new = np.clip(b + frac * (step - b), -30, 30)
                f_new = loglik(b_new)
                if f_new >= f_cur - 1e-9:
                    improved = True
                    break
                frac *= 0.5
            if not improved:
                break
            delta = np.max(np.abs(b_new - b))
            b, f_cur = b_new, f_new
            if delta < tol:
                break
        beta[i] = b
        try:
            A_inv = np.linalg.inv(A)
            se[i] = np.sqrt(np.maximum(np.diag(A_inv), 0))
        except Exception:
            pass
    return beta, se

def run_glm(counts_mat, meta_df, label):
    sf = size_factors(counts_mat)
    Xd = np.column_stack([
        np.ones(len(meta_df)),
        (meta_df['stage'] == 'c2').astype(float),
        (meta_df['stage'] == 'c4').astype(float),
        (meta_df['stage'] == 'c8').astype(float),
        (meta_df['condition'] == 'PA').astype(float),
    ])
    print(f"[debug {label}] sf NaN={np.isnan(sf).sum()} sf min={sf.min():.4g} max={sf.max():.4g}", flush=True)
    print(f"[debug {label}] X shape={Xd.shape} NaN={np.isnan(Xd).sum()}", flush=True)
    print(f"[debug {label}] Y NaN={np.isnan(counts_mat.values).sum()} dtype={counts_mat.values.dtype}", flush=True)
    Y = counts_mat.values.astype(float)
    beta, se = nb_fit(Y, Xd, sf)
    print(f"[debug {label}] beta NaN={np.isnan(beta).sum()}/{beta.size} beta cond range={np.nanmin(beta[:,-1]):.3g}..{np.nanmax(beta[:,-1]):.3g}", flush=True)
    res = pd.DataFrame({
        'gene': counts_mat.index,
        'gene_symbol': [gene_symbol.get(g, g) for g in counts_mat.index],
        'log2FoldChange': beta[:, -1] / LN2,
        'lfcSE': se[:, -1] / LN2,
        'baseMean': counts_mat.values.mean(axis=1),
    })
    return res

# ---------- v3 gene sets ----------
s4 = pd.read_csv(GS)
assert set(s4['factor'].unique()) == set(FACTORS), s4['factor'].unique()
for fac in FACTORS:
    assert set(s4[s4['factor'] == fac]['gene']) == set(s4[s4[fac + '_member'] == True]['gene']), fac

# ---------- VALIDATION: cell-level NB-GLM vs m15 pydeseq2 ----------
print("\n== validation: cell-level NB-GLM vs m15 pydeseq2 ==", flush=True)
meta_cell = meta[['condition', 'stage']].copy()
cell_keep = [c for c in counts.index if ((counts >= 10).loc[c].sum() >= 3)]
set_genes = set()
for fac in FACTORS:
    set_genes |= set(s4[s4['factor'] == fac]['gene'].tolist())
set_ids = [g for g, s in gene_symbol.items() if s in set_genes and g in cell_keep]
other = [c for c in cell_keep if c not in set(set_ids)]
rng.shuffle(other)
val_ids = set_ids + other[:3000]
res_cell = run_glm(counts.loc[val_ids], meta_cell, 'cell')
m15 = pd.read_csv(_p("data/processed/deseq2/m15_deseq2_overall_IVFvsPA_stageAdj.csv"))
mg = res_cell.merge(m15[['gene', 'log2FoldChange']], on='gene', suffixes=('_glm', '_pyde'))
ok = mg[(mg['log2FoldChange_glm'].abs() < 25) & (mg['log2FoldChange_pyde'].abs() < 25)]
r_all = spearmanr(mg['log2FoldChange_glm'], mg['log2FoldChange_pyde']).statistic
r_ok = spearmanr(ok['log2FoldChange_glm'], ok['log2FoldChange_pyde']).statistic
print(f"genes compared: {len(mg)}; spearman all={r_all:.3f}; |lfc|<25 subset n={len(ok)} r={r_ok:.3f}", flush=True)
mg.to_csv(os.path.join(RES, "validation_cell_glm_vs_m15_v3.csv"), index=False)

# ---------- embryo-level pseudobulk GLM ----------
print("\n== embryo-level pseudobulk NB-GLM ==", flush=True)
meta_emb = meta.groupby('embryo').agg({'condition': 'first', 'stage': 'first'}).loc[counts_f.columns]
res_emb = run_glm(counts_f, meta_emb, 'embryo')
res_emb.to_csv(os.path.join(RES, "nbglm_embryo_level_PAvsIVF_stageAdj_v3.csv"), index=False)

# ---------- gene-set permutation test (Table 2 protocol) ----------
MF = _p("data", "processed", "m4_mofa")
lfc_by_sym = {}
for _, r in res_emb.iterrows():
    s = r['gene_symbol']
    if isinstance(s, str) and not s.startswith('ENSSSCG'):
        lfc_by_sym[s] = float(r['log2FoldChange'])
pig = pd.read_csv(os.path.join(MF, "rna_view_for_mofa.csv"), index_col=0)
pig_mean = pig.mean(axis=0)
bg_genes = [g for g in lfc_by_sym if g in pig_mean.index]
bg_expr = pig_mean[bg_genes].values
bg_lfc = np.array([lfc_by_sym[g] for g in bg_genes])
edges = np.percentile(bg_expr, np.arange(0, 101, 10))
bg_bucket = np.clip(np.digitize(bg_expr, edges) - 1, 0, 9)
bmap = defaultdict(list)
for i, b in enumerate(bg_bucket):
    bmap[int(b)].append(i)
bmap = {b: np.array(v) for b, v in bmap.items()}

N_PERM = 10000
def gene_set_test(genes):
    genes_in = [g for g in genes if g in lfc_by_sym]
    obs_expr = [pig_mean[g] if g in pig_mean.index else bg_expr.mean() for g in genes_in]
    obs_b = np.clip(np.digitize(np.array(obs_expr), edges) - 1, 0, 9)
    obs = float(np.mean([lfc_by_sym[g] for g in genes_in]))
    n = len(genes_in)
    rho = np.zeros(N_PERM); used = np.zeros(len(bg_genes), dtype=bool); valid = 0
    for i in range(N_PERM):
        used[:] = False
        picked = np.empty(n, dtype=np.int64); okf = True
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
                okf = False; break
            picked[k] = j; used[j] = True
        if okf:
            rho[valid] = bg_lfc[picked].mean(); valid += 1
    p = (1 + np.sum(np.abs(rho[:valid]) >= abs(obs))) / (1 + valid)
    return obs, p, n, valid

rows = []
for fac in FACTORS:
    genes = s4[s4['factor'] == fac]['gene'].tolist()
    obs, p, n, valid = gene_set_test(genes)
    rows.append({'gene_set': fac, 'mapped_n': n, 'obs_mean_log2FC_embryoPseudo': obs,
                 'empirical_p': p, 'n_valid_perm': valid, 'n_perm': N_PERM, 'seed': 42})
    print(f"{fac}: obs={obs:.3f} p={p:.4f} (mapped {n})", flush=True)
pd.DataFrame(rows).to_csv(os.path.join(RES, "geneset_test_embryo_pseudobulk_nbglm_v3.csv"), index=False)

# ---------- bootstrap over embryos (B=200) for ALL FOUR factors ----------
emb_cols = list(counts_f.columns)
boot_cols = {f'boot_mean_log2FC_{fac}': [] for fac in FACTORS}
print("\n== bootstrap B=200 for all four v3 gene sets ==", flush=True)
for b in range(200):
    cols = []
    for s in ['c1', 'c2', 'c4', 'c8']:
        ivf = [c for c in emb_cols if meta_emb.loc[c, 'condition'] == 'IVF' and meta_emb.loc[c, 'stage'] == s]
        pa = [c for c in emb_cols if meta_emb.loc[c, 'condition'] == 'PA' and meta_emb.loc[c, 'stage'] == s]
        cols += list(rng.choice(ivf, len(ivf), replace=True)) + list(rng.choice(pa, len(pa), replace=True))
    X = np.column_stack([
        np.ones(len(cols)),
        (meta_emb.loc[cols, 'stage'] == 'c2').astype(float),
        (meta_emb.loc[cols, 'stage'] == 'c4').astype(float),
        (meta_emb.loc[cols, 'stage'] == 'c8').astype(float),
        (meta_emb.loc[cols, 'condition'] == 'PA').astype(float),
    ])
    for fac in FACTORS:
        genes = s4[s4['factor'] == fac]['gene'].tolist()
        rows_f = res_emb[res_emb['gene_symbol'].isin(genes)]
        f_genes = rows_f['gene'].tolist()
        sub = counts_f.loc[f_genes, cols]
        sf = size_factors(sub)
        beta, _ = nb_fit(sub.values.astype(float), X, sf)
        boot_cols[f'boot_mean_log2FC_{fac}'].append(float(np.mean(beta[:, -1] / LN2)))
    if (b + 1) % 25 == 0:
        print(f"bootstrap {b+1}/200 done", flush=True)

ci_rows = []
for fac in FACTORS:
    boot = np.array(boot_cols[f'boot_mean_log2FC_{fac}'])
    lo, hi = np.percentile(boot, 2.5), np.percentile(boot, 97.5)
    ci_rows.append({'gene_set': fac, 'B': len(boot), 'ci95_low': lo, 'ci95_high': hi,
                    'boot_mean': boot.mean()})
    print(f"{fac} bootstrap CI95: [{lo:.3f}, {hi:.3f}] (B={len(boot)})", flush=True)

pd.DataFrame(boot_cols).to_csv(os.path.join(RES, "f3_bootstrap200_nbglm_v3.csv"), index=False)
pd.DataFrame(ci_rows).to_csv(os.path.join(RES, "bootstrap_ci_summary_nbglm_v3.csv"), index=False)
print("DONE", flush=True)
