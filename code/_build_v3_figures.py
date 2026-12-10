# -*- coding: utf-8 -*-
"""
REV9 v3 主图重绘（6 张：Fig1/2/3/4/5/8）
数字唯一来源：_revision_20261202/REV9_v4_fact_sheet.md
输出目录：_revision_20261202/figures_v3/（PNG/SVG/PDF，绝不覆盖旧图）
用法：python _build_v3_figures.py [fig1 fig2 fig3 fig4 fig5 fig8]，无参数=全部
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

import os, sys, traceback, json
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams.update({
    'font.family': 'Arial',
    'svg.fonttype': 'none',       # SVG 文字可编辑
    'savefig.dpi': 300,
    'font.size': 7,
    'axes.titlesize': 8,
    'axes.labelsize': 7,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'legend.fontsize': 6,
})
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd
from adjustText import adjust_text

ROOT = _arch_base('E:/Workbuddy/2026-07-27-11-58-27')
BASE = ROOT + '/data/processed'
MF   = BASE + '/m4_mofa'
OUT  = ROOT + '/_revision_20261202/figures_v3'
os.makedirs(OUT, exist_ok=True)

FCOLS = ['F1','F2','F3','F4','F5','F6','F7']
TOP8  = ['HABP2','SLC34A2','SPATS2L','SLC10A3','DAB2','MON1A','USP44','ZP3']
C_RNA, C_METH = '#377EB8', '#FF7F00'
C_SIG, C_NS = '#E41A1C', '#999999'


def plabel(ax, label, x=-0.055, y=1.045, fontsize=10):
    # Panel letter placed OUTSIDE the axes box (top-left), not overlapping data.
    ax.text(x, y, label, transform=ax.transAxes, fontsize=fontsize,
            fontweight='bold', va='bottom', ha='left', zorder=20,
            clip_on=False)


def save(fig, name):
    for ext, kw in (('svg', {}), ('png', {'dpi': 300}), ('pdf', {})):
        fig.savefig(os.path.join(OUT, name + '.' + ext),
                    format=ext, bbox_inches='tight', pad_inches=0.03, **kw)
    plt.close(fig)
    print('  -> saved %s.{svg,png,pdf}' % name)


def read_r2():
    r2 = pd.read_csv(os.path.join(MF, 'mofa_multiomics_r2_per_view_v3.csv'))
    piv = r2.pivot(index='factor', columns='view', values='r2_pct').fillna(0)
    return piv


# ======================================================================
# Fig1 — 整合图谱 + MOFA v3（A-G）
# ======================================================================
def build_fig1():
    print('[Fig1] integrated atlas + MOFA v3 ...')
    meta = pd.read_csv(os.path.join(BASE, 'm2_metadata.csv'))
    umap = pd.read_csv(os.path.join(BASE, 'm2_harmony_umap.csv'))
    fac  = pd.read_csv(os.path.join(MF, 'mofa_multiomics_factors_v3.csv'), index_col=0)
    piv  = read_r2()
    wrna = pd.read_csv(os.path.join(MF, 'mofa_multiomics_weights_RNA_v3.csv'), index_col=0)
    wmet = pd.read_csv(os.path.join(MF, 'mofa_multiomics_weights_METH_v3.csv'), index_col=0)
    top  = pd.read_csv(os.path.join(MF, 'geneset_test', 'v3_F1_top44_geneset_2026-12-03.csv'))
    donor_p = pd.read_csv(os.path.join(MF, 'donor_analysis', 'factor_donor_kruskal_v3.csv'))
    go   = pd.read_csv(os.path.join(MF, 'factor_go_summary_v3.csv'))

    fig = plt.figure(figsize=(9.2, 9.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.02, 1.0, 0.92],
                          hspace=0.52, wspace=0.30,
                          top=0.965, bottom=0.045, left=0.055, right=0.97)

    # A: UMAP (1,910 cells)
    ax = fig.add_subplot(gs[0, 0]); plabel(ax, 'A')
    m = meta.copy()
    m['u1'] = umap['UMAP1_harmony'].values
    m['u2'] = umap['UMAP2_harmony'].values
    stages = sorted(m['stage_group'].dropna().unique(), key=str)
    cmap = plt.cm.tab10
    for i, s in enumerate(stages):
        sub = m[m['stage_group'] == s]
        if len(sub):
            ax.scatter(sub['u1'], sub['u2'], s=7, alpha=0.55,
                       c=[cmap(i % 10)], label=s, rasterized=True)
    ax.set_title('Porcine atlas (1,910 cells)', fontweight='bold')
    ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), fontsize=5,
              ncol=4, markerscale=2, frameon=True, framealpha=0.9,
              columnspacing=0.6, handletextpad=0.3)
    ax.set_xlim(-8, 22); ax.tick_params(labelsize=6)

    # B: factor scores heatmap (32 GV oocytes)
    ax = fig.add_subplot(gs[0, 1]); plabel(ax, 'B')
    im = ax.imshow(fac[FCOLS].values.T, aspect='auto', cmap='RdBu_r', vmin=-2, vmax=2)
    ax.set_yticks(range(7)); ax.set_yticklabels(FCOLS, fontsize=6)
    ax.set_xticks([]); ax.set_xlabel('32 GV oocytes', fontsize=7)
    ax.set_title('Factor scores (z-scaled)', fontweight='bold')
    cb = fig.colorbar(im, ax=ax, shrink=0.78, aspect=18, pad=0.02)
    cb.ax.tick_params(labelsize=6)

    # C: v3 variance structure — fact sheet §1
    ax = fig.add_subplot(gs[0, 2]); plabel(ax, 'C')
    x = np.arange(7); w = 0.36
    mv = [piv.loc[f, 'METH'] if f in piv.index else 0 for f in FCOLS]
    rv = [piv.loc[f, 'RNA'] if f in piv.index else 0 for f in FCOLS]
    ax.bar(x - w/2, mv, w, color=C_METH, edgecolor='black', lw=0.5, label='METH')
    ax.bar(x + w/2, rv, w, color=C_RNA, edgecolor='black', lw=0.5, label='RNA')
    for i in range(7):
        if mv[i] >= 0.4:
            ax.text(i - w/2, mv[i] + 1.3, '%.1f%%' % mv[i], ha='center', fontsize=5.5)
        if rv[i] >= 0.4:
            ax.text(i + w/2, rv[i] + 1.3, '%.1f%%' % rv[i], ha='center', fontsize=5.5)
        elif rv[i] > 0:
            # Stagger tiny labels at two heights so adjacent values do not stack.
            ax.text(i + w/2, 2.6 if i % 2 == 0 else 4.1, '%.3f%%' % rv[i], ha='center',
                    fontsize=4.6, color=C_RNA)
    ax.set_xticks(x); ax.set_xticklabels(FCOLS, fontsize=6)
    ax.set_ylabel('Variance explained (%)'); ax.set_ylim(0, 66); ax.set_xlim(-0.65, 6.65)
    ax.set_title('Per-view variance', fontweight='bold')
    ax.legend(fontsize=6, loc='upper right')

    # D: cross-view weight correlation — fact sheet §1 max|r|=0.132 (F2)
    ax = fig.add_subplot(gs[1, 0]); plabel(ax, 'D', y=1.16)
    common = wrna.index.intersection(wmet.index)
    rvals = np.array([np.corrcoef(wrna.loc[common, f], wmet.loc[common, f])[0, 1]
                      for f in FCOLS])
    cols = [C_SIG if abs(r) == np.max(np.abs(rvals)) else C_NS for r in rvals]
    ax.bar(FCOLS, rvals, color=cols, edgecolor='black', lw=0.5, width=0.6)
    ax.axhline(0, color='gray', lw=0.8)
    ax.set_ylim(-0.05, 0.20)
    ax.set_ylabel('RNA–METH weight r'); ax.set_xlabel('Factor')
    ax.set_title('Cross-view weight correlation (max|r|=0.132, F2)', fontweight='bold')
    ax.text(0.5, 0.90, 'No strong RNA–METH weight coupling', transform=ax.transAxes,
            ha='center', fontsize=6, color='#555555')

    # E: donor stratification — fact sheet §5 all NS
    ax = fig.add_subplot(gs[1, 1]); plabel(ax, 'E')
    dcol = {'AF1':'#E41A1C','AF2':'#377EB8','AF3':'#4DAF4A','AF4':'#984EA3','AF5':'#FF7F00'}
    offs = np.linspace(-0.22, 0.22, 5)
    for fi, f in enumerate(FCOLS):
        for di, d in enumerate(dcol):
            vals = fac.loc[fac.index.str.startswith(d), f].values
            if len(vals):
                jit = np.random.RandomState(42 + fi*5 + di).normal(0, 0.02, len(vals))
                ax.scatter(np.full(len(vals), fi + 1 + offs[di]) + jit, vals,
                           c=dcol[d], s=9, alpha=0.6, edgecolors='none',
                           label=d if fi == 0 else '')
    ax.set_xticks(range(1, 8)); ax.set_xticklabels(FCOLS, fontsize=6)
    ax.axhline(0, color='gray', ls='--', lw=0.5)
    ax.set_xlabel('Factor'); ax.set_ylabel('Score')
    ax.set_title('Factor scores by follicle stage (all NS)', fontweight='bold')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=5,
              fontsize=5, markerscale=0.8, frameon=True, framealpha=0.9)
    ax.tick_params(labelsize=6)

    # F: F1 RNA vs METH weights, v3 top8 annotated — fact sheet §2
    ax = fig.add_subplot(gs[1, 2]); plabel(ax, 'F')
    ax.scatter(wrna['F1'].values, wmet['F1'].values, c='gray', alpha=0.2, s=3)
    texts = []
    for g in TOP8:
        if g in wrna.index and g in wmet.index:
            texts.append(ax.annotate(g, (wrna.loc[g, 'F1'], wmet.loc[g, 'F1']),
                                     fontsize=6, fontweight='bold', color=C_SIG))
    adjust_text(texts, ax=ax, force_text=0.5, force_points=0.35,
                arrowprops=dict(arrowstyle='-', color='#999999', lw=0.4))
    ax.set_xlabel('F1 RNA weight'); ax.set_ylabel('F1 METH weight')
    ax.set_title('F1 weights: RNA vs METH (top8)', fontweight='bold')
    ax.axhline(0, color='gray', lw=0.5); ax.axvline(0, color='gray', lw=0.5)
    ax.ticklabel_format(axis='x', style='sci', scilimits=(0, 0))
    ax.tick_params(labelsize=6)

    # G: GO v3 — all factors n_q05=0, best q=0.0569 (superseded v2 terms removed)
    ax = fig.add_subplot(gs[2, :]); plabel(ax, 'G')
    go = go.sort_values('best_q')
    ys = np.arange(len(go))
    ax.barh(ys, -np.log10(go['best_q'].values),
            color=[{'F1':C_RNA,'F2':C_METH,'F4':'#4DAF4A','F6':'#984EA3'}.get(f, C_NS)
                   for f in go['factor']], edgecolor='black', lw=0.5, height=0.6)
    ax.axvline(-np.log10(0.05), color=C_SIG, ls='--', lw=1)
    ax.text(-np.log10(0.05) + 0.03, len(go)-0.4, 'BH q=0.05', color=C_SIG, fontsize=6)
    ax.set_yticks(ys)
    # Explicit ellipsis marks truncation so long GO terms are not read as cut-off bugs.
    ax.set_yticklabels(['%s (%s): %s' % (r.factor, r.view,
                        (str(r.best_term)[:42] + '…') if len(str(r.best_term)) > 42
                        else str(r.best_term)) for r in go.itertuples()], fontsize=6)
    ax.set_xlabel('-log10(best BH q)')
    ax.set_title('GO enrichment — no term reached q<0.05 (min q=0.0569; n_q05=0)',
                 fontweight='bold')
    # Bars are equal-length by construction: all four factors share the SAME
    # pooled-BH best q (0.056864); note placed ABOVE the axes (title line) so it
    # never overlaps any bar.
    ax.text(1.0, 1.16,
            'All four factors share one pooled-BH best q = 0.0569\n'
            '(bars are equal-length by construction, not a plotting artifact)',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=5.6,
            color='#444444', linespacing=1.3, clip_on=False)
    # Widen x-limit so bars do not run to the right edge (shorter bars, cleaner layout);
    # data values are unchanged.
    ax.set_xlim(0, 1.62)
    ax.invert_yaxis(); ax.tick_params(labelsize=6)

    save(fig, 'Fig1_mofa_v3')
    print('[Fig1] panels: A UMAP / B factor scores / C variance v3 / D cross-view r / E donor NS / F F1 weights top8 / G GO NS')


# ======================================================================
# Fig2 — 跨物种 v3 formal ortholog（A-D）
# ======================================================================
def build_fig2():
    print('[Fig2] cross-species v3 formal ortholog ...')
    perm = pd.read_csv(os.path.join(MF, 'cross_species_permutation_results_formal_v3.csv'))
    ortho = pd.read_csv(os.path.join(MF, 'cross_species_ortholog_mapping_formal_v3.csv'))
    fh = perm[perm.comparison == 'F1_pig-human'].iloc[0]
    fm = perm[perm.comparison == 'F1_pig-mouse'].iloc[0]
    gh = perm[perm.comparison == 'genome_wide_pig-human'].iloc[0]
    gm = perm[perm.comparison == 'genome_wide_pig-mouse'].iloc[0]
    n_h = int(ortho['in_human_formal'].sum())
    n_m = int(ortho['in_mouse_formal'].sum())
    n_both = int((ortho['in_human_formal'] & ortho['in_mouse_formal']).sum())

    fig, axes = plt.subplots(2, 2, figsize=(6.4, 5.6))
    axes = axes.flatten()

    # A: ortholog overlap
    ax = axes[0]; plabel(ax, 'A')
    cats = ['Pig+Human\n+Mouse', 'Pig+Human\nonly', 'Pig+Mouse\nonly', 'Pig only']
    vals = [n_both, n_h-n_both, n_m-n_both, 44-n_h-n_m+n_both]
    cc = [C_RNA, '#4DAF4A', C_METH, C_NS]
    ax.bar(cats, vals, color=cc, edgecolor='black', lw=0.5, width=0.6)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.5, str(v), ha='center', fontsize=6, fontweight='bold')
    ax.set_ylabel('Number of F1 genes')
    ax.set_title('Formal ortholog overlap (n=44 F1 genes)', fontweight='bold')
    ax.tick_params(labelsize=6)

    # B: pig-human
    ax = axes[1]; plabel(ax, 'B')
    hu = ortho[ortho['in_human_formal']].dropna(subset=['pig_GV_mean','human_mean'])
    ax.scatter(hu['pig_GV_mean'], hu['human_mean'], c=C_RNA, alpha=0.65,
               s=24, edgecolors='black', lw=0.3)
    tt = []
    for g in TOP8:
        sub = hu[hu.pig_gene == g]
        if len(sub):
            tt.append(ax.annotate(g, (sub.pig_GV_mean.values[0], sub.human_mean.values[0]),
                                  fontsize=5.5, fontweight='bold'))
    if tt:
        adjust_text(tt, ax=ax, force_text=0.6, force_points=0.6, expand=(1.15, 1.25),
                    arrowprops=dict(arrowstyle='-', color='#999999', lw=0.4))
    ax.set_xlabel('Pig GV mean expr.'); ax.set_ylabel('Human preimpl. mean expr.')
    ax.set_title('Pig–human F1: rho=0.162, n=39, perm P=0.794 (NS)', fontweight='bold')
    ax.text(0.03, 0.95, 'genome-wide: rho=0.288 (n=2,273, P=8.3e-45)',
            transform=ax.transAxes, fontsize=5.5, va='top', color='#555555')
    ax.tick_params(labelsize=6)

    # C: pig-mouse
    ax = axes[2]; plabel(ax, 'C')
    mo = ortho[ortho['in_mouse_formal']].dropna(subset=['pig_GV_mean','mouse_mean'])
    ax.scatter(mo['pig_GV_mean'], mo['mouse_mean'], c=C_METH, alpha=0.65,
               s=24, edgecolors='black', lw=0.3)
    tt = []
    for g in TOP8:
        sub = mo[mo.pig_gene == g]
        if len(sub):
            tt.append(ax.annotate(g, (sub.pig_GV_mean.values[0], sub.mouse_mean.values[0]),
                                  fontsize=5.5, fontweight='bold'))
    if tt:
        adjust_text(tt, ax=ax, force_text=0.6, force_points=0.6, expand=(1.15, 1.25),
                    arrowprops=dict(arrowstyle='-', color='#999999', lw=0.4))
    ax.set_xlabel('Pig GV mean expr.'); ax.set_ylabel('Mouse preimpl. mean expr.')
    ax.set_title('Pig–mouse F1: rho=0.080, n=35, perm P=0.828 (NS)', fontweight='bold')
    ax.text(0.03, 0.95, 'genome-wide: rho=0.206 (n=2,156, P=5.0e-22)',
            transform=ax.transAxes, fontsize=5.5, va='top', color='#555555')
    ax.tick_params(labelsize=6)

    # D: grouped bar — F1 set vs genome-wide rho by species (data-driven)
    ax = axes[3]; plabel(ax, 'D', y=1.22)
    species = ['Pig–human', 'Pig–mouse']
    f1_rho  = [fh.rho, fm.rho]
    gw_rho  = [gh.rho, gm.rho]
    f1_perm = [fh.expr_matched_perm_p, fm.expr_matched_perm_p]
    x = np.arange(2); w = 0.34
    b1 = ax.bar(x - w/2, f1_rho, w, label='F1 set', color=C_RNA,
                edgecolor='black', lw=0.5)
    b2 = ax.bar(x + w/2, gw_rho, w, label='Genome-wide', color=C_METH,
                edgecolor='black', lw=0.5)
    for b, v, p, nom, n in zip(b1, f1_rho, f1_perm,
                               [fh.nominal_p, fm.nominal_p],
                               [int(fh.n_genes), int(fm.n_genes)]):
        ax.text(b.get_x()+b.get_width()/2, v+0.008,
                'rho=%.3f\nnom P=%.3f\nperm P=%.3f (NS)\nn=%d' % (v, nom, p, n),
                ha='center', va='bottom', fontsize=5.0)
    for b, v, n, gp, gtext in zip(
            b2, gw_rho, [int(gh.n_genes), int(gm.n_genes)],
            [gh.nominal_p, gm.nominal_p], ['8.3e-45', '5.0e-22']):
        ax.text(b.get_x()+b.get_width()/2, v+0.008,
                'rho=%.3f\nP=%s\nn=%s' % (v, gtext, format(n, ',')),
                ha='center', va='bottom', fontsize=5.0)
    ax.set_xticks(x); ax.set_xticklabels(species, fontsize=6)
    ax.set_ylabel('Spearman rho (formal orthologs)')
    ax.set_ylim(0, max(gw_rho)*1.55)
    ax.set_title('F1 set does not exceed matched background\n'
                 '(F1 NS; genome-wide significant; symbol-matching superseded)',
                 fontweight='bold', fontsize=7.0)
    ax.legend(fontsize=5.5, loc='upper left', frameon=False)
    ax.tick_params(labelsize=6)

    fig.tight_layout()
    save(fig, 'Fig2_crossspecies_v3')
    print('[Fig2] panels: A overlap / B human rho0.162 perm0.794 / C mouse rho0.080 perm0.828 / D NS summary')


# ======================================================================
# Fig3 — atlas 投影 v3（A-F，按新顺序：RNA-F4 主结果）
# ======================================================================
def build_fig3():
    print('[Fig3] atlas projection v3 (reordered) ...')
    lofo = pd.read_csv(os.path.join(MF, 'lo_dataset', 'lofo_bootstrap_summary_v3.csv'))
    srn = pd.read_csv(os.path.join(MF, 'm25_v3_stage_mean_rna.csv'), index_col=0)
    srm = pd.read_csv(os.path.join(MF, 'm25_v3_stage_mean_meth.csv'), index_col=0)
    pc  = pd.read_csv(os.path.join(MF, 'm25_v3_atlas_projection_rna.csv'), index_col=0)
    stages = ['E0','E1','E2','E3','E4','E5','E6','E7','E8','E9','E10']
    xi = np.arange(11)
    lofo['key'] = lofo['assay'] + '_' + lofo['factor']

    def row(assay, fac):
        r = lofo[lofo.key == assay+'_'+fac].iloc[0]
        return (float(r.full_rho), float(r.full_p), float(r.lofo_max_abs_delta),
                float(r.ci_lo), float(r.ci_hi))

    def zs(table, fac):
        v = np.array([table.loc[s, fac] if s in table.index else np.nan for s in stages])
        ok = ~np.isnan(v)
        z = np.full_like(v, np.nan, dtype=float)
        z[ok] = (v[ok] - np.nanmean(v[ok])) / (np.nanstd(v[ok]) if np.nanstd(v[ok]) > 0 else 1)
        return z

    fig, axes = plt.subplots(3, 2, figsize=(6.6, 8.2))
    axes = axes.flatten()

    def traj(ax, assay, fac, letter, color, title):
        plabel(ax, letter)
        z = zs(srn if assay == 'RNA' else srm, fac)
        rho, p, dlt, lo, hi = row(assay, fac)
        ax.plot(xi, z, '-o', color=color, lw=1.8, markersize=4.5)
        ax.fill_between(xi, z - 0.28, z + 0.28, alpha=0.12, color=color)
        ax.set_xticks(xi[::2]); ax.set_xticklabels(stages[::2], fontsize=6, rotation=30)
        ax.set_ylabel('z-scored projection')
        ax.set_title(title, fontweight='bold', color=color, fontsize=7.5)
        ax.text(0.03, 0.06, 'rho=%+.3f, P=%.1e, LOFO d=%.3f, CI[%.3f,%.3f]'
                % (rho, p, dlt, lo, hi), transform=ax.transAxes, fontsize=5.3,
                color='#333333')
        ax.tick_params(labelsize=6)

    # A: RNA F4 (main)
    traj(axes[0], 'RNA', 'F4', 'A', '#4DAF4A', 'RNA F4: zygotic-activation structure (main)')
    # B: METH F6
    traj(axes[1], 'METH', 'F6', 'B', C_METH, 'METH F6: stage-associated decline')
    # C: METH F2
    traj(axes[2], 'METH', 'F2', 'C', '#984EA3', 'METH F2: decline')
    # D: F3 dual view
    ax = axes[3]; plabel(ax, 'D')
    for assay, table, color, tag in [('RNA', srn, '#4DAF4A', 'RNA'), ('METH', srm, C_METH, 'METH')]:
        z = zs(table, 'F3'); rho, p, dlt, lo, hi = row(assay, 'F3')
        ax.plot(xi, z, '-o', color=color, lw=1.6, markersize=4, label='%s F3 (rho=%+.3f)' % (tag, rho))
    ax.set_xticks(xi[::2]); ax.set_xticklabels(stages[::2], fontsize=6, rotation=30)
    ax.set_ylabel('z-scored projection'); ax.legend(fontsize=5.5)
    ax.set_title('F3 dual-view positive association', fontweight='bold', fontsize=7.5)
    ax.text(0.03, 0.06, 'METH F3 rho=+0.700 P=0.016; RNA F3 rho=+0.727 P=0.011',
            transform=ax.transAxes, fontsize=5.2, color='#333333')
    ax.tick_params(labelsize=6)

    # E: all factors z-normalized
    ax = axes[4]; plabel(ax, 'E')
    palette = dict(zip(FCOLS, plt.cm.tab10.colors))
    for assay, table, ls in [('RNA', srn, '-'), ('METH', srm, '--')]:
        for f in FCOLS:
            ax.plot(xi, zs(table, f), ls=ls, lw=1.0, color=palette[f], alpha=0.7)
    ax.axhline(0, color='gray', lw=0.5)
    ax.set_xticks(xi[::2]); ax.set_xticklabels(stages[::2], fontsize=6, rotation=30)
    ax.set_ylabel('z-scored projection')
    ax.set_title('All factor trajectories (solid=RNA, dash=METH)', fontweight='bold', fontsize=7.5)
    # Color legend so each colored trajectory can be matched to its factor.
    for f in FCOLS:
        ax.plot([], [], color=palette[f], lw=1.5, label=f)
    ax.legend(fontsize=5, ncol=4, loc='upper right', frameon=True,
              framealpha=0.85, title='Factor color')
    ax.text(0.03, 0.05, 'Nominal P uncorrected; descriptive only',
            transform=ax.transAxes, fontsize=5.2, color='#555555')
    ax.tick_params(labelsize=6)

    # F: per-cell RNA F4 (829 cells, GSE168106)
    ax = axes[5]; plabel(ax, 'F')
    order = sorted(pc['stage'].unique(), key=lambda s: int(s[1:]))
    for j, s in enumerate(order):
        sub = pc[pc.stage == s]
        if len(sub):
            ax.violinplot(sub['F4'].values, positions=[j], showmeans=True,
                          showmedians=False, widths=0.7)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=5.5, rotation=45)
    ax.set_ylabel('RNA F4 projected score')
    ax.set_title('Per-cell RNA F4 (829 cells; GSE168106)', fontweight='bold', fontsize=7.5)
    ax.tick_params(labelsize=6)

    fig.tight_layout()
    save(fig, 'Fig3_atlas_projection_v3')
    print('[Fig3] panels: A RNA-F4 rho+0.873 / B METH-F6 -0.945 / C METH-F2 -0.773 / D F3 dual / E all / F per-cell F4')


# ======================================================================
# Fig4 — 扰动阴性对照（A-D）
# ======================================================================
def build_fig4():
    print('[Fig4] perturbation negative check v3 ...')
    pert = pd.read_csv(os.path.join(MF, 'perturbation_perm', 'perturbation_permutation_results_v3.csv'))
    fac  = pd.read_csv(os.path.join(MF, 'mofa_multiomics_factors_v3.csv'), index_col=0)

    fig, axes = plt.subplots(2, 2, figsize=(6.6, 5.6))
    axes = axes.flatten()

    # A: DNMT1 perturbation in F1-F2 space (representative simulation)
    ax = axes[0]; plabel(ax, 'A')
    ax.scatter(fac['F1'], fac['F2'], s=14, alpha=0.5, c='gray', edgecolors='none')
    ax.annotate('', xy=(1.1, 0.15), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle='->', color=C_METH, lw=2))
    ax.annotate('PA deviation', (1.1, 0.15), fontsize=6, color=C_METH)
    ax.annotate('', xy=(0.05, -0.95), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle='->', color=C_RNA, lw=2))
    ax.annotate('DNMT1 perturbation\ncos=-2.2e-5 (~0)', (0.05, -0.95),
                fontsize=5.5, color=C_RNA, ha='left', va='top')
    ax.axhline(0, color='gray', lw=0.5); ax.axvline(0, color='gray', lw=0.5)
    ax.set_xlabel('MOFA F1'); ax.set_ylabel('MOFA F2')
    ax.set_title('DNMT1 perturbation (representative)', fontweight='bold')
    ax.tick_params(labelsize=6)

    # B: |cos| eight regulators — all <0.002
    ax = axes[1]; plabel(ax, 'B')
    p = pert.set_index('tf')['observed_cos_sim'].abs().sort_values()
    ax.barh(range(len(p)), p.values, color=C_NS, edgecolor='black', lw=0.5, height=0.65)
    ax.set_yticks(range(len(p))); ax.set_yticklabels(p.index, fontsize=6)
    ax.set_xlim(0, 0.0022); ax.axvline(0.002, color=C_SIG, ls='--', lw=1)
    ax.text(0.00202, 0.3, '0.002', color=C_SIG, fontsize=5.5)
    # Simple ×10^-3 ticks so labels never run together.
    ax.set_xticks([0, 0.0005, 0.001, 0.0015, 0.002])
    ax.set_xticklabels(['0', '0.5', '1.0', '1.5', '2.0'], fontsize=6)
    ax.set_xlabel(r'|cosine similarity| to PA deviation ($\times 10^{-3}$)')
    ax.set_title('All |cos| < 0.002 (DNMT1 -2.2e-5; ATF3 0.0012)', fontweight='bold', fontsize=7.5)
    ax.tick_params(labelsize=6)

    # C: TF-label-shuffle P — none significant
    ax = axes[2]; plabel(ax, 'C')
    pv = pert.set_index('tf')['tf_label_perm_p'].dropna().sort_values()
    ax.bar(range(len(pv)), pv.values, color=C_NS, edgecolor='black', lw=0.5, width=0.6)
    ax.axhline(0.05, color=C_SIG, ls='--', lw=1)
    ax.text(len(pv)-0.5, 0.06, 'P=0.05', color=C_SIG, fontsize=5.5, ha='right')
    ax.set_xticks(range(len(pv))); ax.set_xticklabels(pv.index, fontsize=5.5, rotation=45, ha='right')
    ax.set_ylabel('TF-label shuffle P')
    ax.set_title('TF-label shuffle: none significant (min P=0.123, ATF3)',
                 fontweight='bold', fontsize=7.5)
    ax.tick_params(labelsize=6)

    # D: dual-threshold scatter — |cos| vs TF-label-shuffle significance
    ax = axes[3]; plabel(ax, 'D')
    pt = pert.dropna(subset=['tf_label_perm_p']).copy()
    pt['abscos'] = pt.observed_cos_sim.abs()
    pt['neglogp'] = -np.log10(pt.tf_label_perm_p.values)
    for _, r in pt.iterrows():
        col = '#FF7F00' if r.tf == 'ATF3' else C_NS
        sz = 34 if r.tf == 'ATF3' else 22
        ax.scatter(r.abscos, r.neglogp, s=sz, color=col,
                   edgecolor='black', lw=0.4, zorder=3)
    tt = [ax.annotate(r.tf, (r.abscos, r.neglogp), fontsize=5.4,
                      fontweight='bold' if r.tf == 'ATF3' else 'normal',
                      color='#FF7F00' if r.tf == 'ATF3' else '#333333',
                      bbox=dict(boxstyle='round,pad=0.12', facecolor='white',
                                edgecolor='none', alpha=0.75))
          for _, r in pt.iterrows()]
    adjust_text(tt, ax=ax, force_text=0.8, force_points=0.8,
                expand=(1.15, 1.3))
    ax.axvline(0.002, color=C_SIG, ls='--', lw=1)
    ax.axhline(-np.log10(0.05), color=C_SIG, ls='--', lw=1)
    # Horizontal label near the top of the vertical line; avoids being struck
    # through by both dashed threshold lines (previous rotated label was unreadable).
    ax.text(0.00145, 1.63, '|cos|=0.002', color=C_SIG, fontsize=5.3,
            ha='center', va='bottom')
    ax.text(0.00006, -np.log10(0.05)+0.04, 'P=0.05', color=C_SIG, fontsize=5.3)
    ax.set_xlim(-0.00008, 0.0023)
    ax.set_ylim(-0.08, 1.7)
    ax.set_xticks([0, 0.0005, 0.001, 0.0015, 0.002])
    ax.set_xticklabels(['0', '0.5', '1.0', '1.5', '2.0'], fontsize=6)
    ax.set_xlabel(r'|cosine similarity| to PA deviation ($\times 10^{-3}$)')
    ax.set_ylabel('−log10(TF-label shuffle P)')
    ax.set_title('All regulators in NS quadrant (min P=0.123, ATF3)',
                 fontweight='bold', fontsize=7.2)
    # Note placed ABOVE the axes (title line) so it never covers any TF label.
    ax.text(1.0, 1.30,
            'ATF3 sampled-null P<2e-4 is nominal (negligible |cos|=0.0012);\n'
            'TF-label shuffle is primary: min nominal P=0.123, min BH-adj P=0.986\n'
            '(both ATF3); no regulator significant. No priority assigned.',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=5.2,
            color='#444444', linespacing=1.3, clip_on=False)
    ax.tick_params(labelsize=6)

    fig.tight_layout()
    save(fig, 'Fig4_perturbation_v3')
    print('[Fig4] panels: A DNMT1 F1-F2 / B |cos|<0.002 / C shuffle P min0.123 / D null schematic (all NS)')


# ======================================================================
# Fig5 — 基因集 PA/IVF 重分析 v3（A-E）
# ======================================================================
def build_fig5():
    print('[Fig5] gene-set PA/IVF v3 ...')
    gs = pd.read_csv(os.path.join(MF, 'geneset_test', 'gene_set_permutation_results_v3.csv'))
    s4 = pd.read_csv(os.path.join(MF, 'geneset_test', 'Table_S4_gene_set_membership_v3.csv'))
    nb = pd.read_csv(os.path.join(MF, 'geneset_test', 'embryo_pseudobulk_deseq2_v3',
                                  'nbglm_embryo_level_PAvsIVF_stageAdj_v3.csv'))
    zeros = ['ID2','COL4A2','CLU','ACTA2','MAGED1','TSPAN6','CORO1B',
             'RCN1','ITM2C','SPARC','ANXA6','FKBP10']
    g4 = gs[gs.gene_set == 'F4'].iloc[0]
    g1 = gs[gs.gene_set == 'F1'].iloc[0]

    fig = plt.figure(figsize=(9.4, 6.4))
    gsp = fig.add_gridspec(2, 3, hspace=0.48, wspace=0.32,
                           top=0.94, bottom=0.08, left=0.06, right=0.975)

    # A: F4 gene-set negative aggregate + 12 structural zeros
    ax = fig.add_subplot(gsp[0, 0]); plabel(ax, 'A')
    f4genes = set(s4[s4.F4_member == True].gene)
    nb4 = nb[nb.gene_symbol.isin(f4genes)].dropna(subset=['log2FoldChange'])
    nz = nb4[~nb4.gene_symbol.isin(zeros)].sort_values('log2FoldChange')
    ax.barh(range(len(nz)), nz.log2FoldChange.values,
            color=[C_SIG if v < 0 else '#4DAF4A' for v in nz.log2FoldChange.values],
            height=0.7, edgecolor='none')
    ax.axvline(0, color='gray', lw=0.6)
    ax.set_xlabel('Stage-adjusted log2FC (PA vs IVF)')
    ax.set_title('F4: 36/44 mapped, mean -3.52\nP=0.0002, BH=0.0008', fontweight='bold', fontsize=7.5)
    ax.text(0.03, 0.97, '12 structural zeros (PA all-zero):\n' + ', '.join(zeros) +
            '\nmedian -6.30; detectable n=20 mean -3.02',
            transform=ax.transAxes, fontsize=4.2, va='top', color='#333333',
            bbox=dict(facecolor='white', edgecolor='#BBBBBB', alpha=0.88,
                      boxstyle='round,pad=0.25'))
    ax.set_yticks(range(len(nz))); ax.set_yticklabels(nz.gene_symbol.values, fontsize=4.0)
    ax.tick_params(labelsize=6)

    # B: F1 gene-level log2FC with v3 top8
    ax = fig.add_subplot(gsp[0, 1]); plabel(ax, 'B')
    f1g = s4[s4.F1_member == True].dropna(subset=['log2FoldChange']).copy()
    f1g = f1g.sort_values('log2FoldChange')
    cols = [C_SIG if g in TOP8 else C_NS for g in f1g.gene]
    ax.barh(range(len(f1g)), f1g.log2FoldChange.values, color=cols, height=0.7, edgecolor='none')
    ax.axvline(0, color='gray', lw=0.6)
    # Only the v3 top8 genes are named (on the y-axis, in red) so labels stay
    # legible; naming all 33 bars would overlap at this panel height.
    top_idx = [i for i, g in enumerate(f1g.gene) if g in TOP8]
    ax.set_yticks(top_idx)
    ax.set_yticklabels([f1g.gene.values[i] for i in top_idx], fontsize=4.8, color=C_SIG)
    ax.set_xlabel('Stage-adjusted log2FC')
    ax.set_title('F1 gene-level: 33/44 mapped, mean -1.50\nempirical P=0.2157 (NS); red labels=top8',
                 fontweight='bold', fontsize=7.5)
    ax.tick_params(labelsize=6)

    # C: gene-level stage-adjusted LFC heatmap (descriptive)
    ax = fig.add_subplot(gsp[0, 2]); plabel(ax, 'C')
    sets = ['F1_member','F2_member','F4_member','F6_member']
    mat, rowlab = [], []
    for c in sets:
        sub = s4[s4[c] == True].dropna(subset=['log2FoldChange']).head(14)
        mat.append(sub.log2FoldChange.values)
        rowlab.append(c.replace('_member',''))
    maxlen = max(len(r) for r in mat)
    M = np.full((4, maxlen), np.nan)
    for i, r in enumerate(mat):
        M[i, :len(r)] = r
    im = ax.imshow(M, aspect='auto', cmap='RdBu_r', vmin=-8, vmax=8)
    ax.set_yticks(range(4)); ax.set_yticklabels(rowlab, fontsize=6)
    ax.set_xlabel('Genes (up to 14 per set)')
    ax.set_title('Gene-level stage-adjusted LFC\n(descriptive; per-stage values not shown)',
                 fontweight='bold', fontsize=7.5)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, aspect=16, pad=0.02)
    cb.ax.tick_params(labelsize=5.5)

    # D: gene-set mean LFC — only F4 survives BH
    ax = fig.add_subplot(gsp[1, 0]); plabel(ax, 'D')
    order = ['F1','F2','F4','F6']
    means = [float(gs[gs.gene_set == f].obs_mean_log2FC.iloc[0]) for f in order]
    bh = [float(gs[gs.gene_set == f].bh_adj_p.iloc[0]) for f in order]
    cols = [C_SIG if b < 0.05 else C_NS for b in bh]
    bars = ax.bar(order, means, color=cols, edgecolor='black', lw=0.5, width=0.6)
    ax.axhline(0, color='gray', lw=0.6)
    for b, m, p in zip(bars, means, bh):
        ax.text(b.get_x() + b.get_width()/2, m + (-0.25 if m < 0 else 0.15),
                '%.2f\nBH=%.4f%s' % (m, p, '*' if p < 0.05 else ''),
                ha='center', va='top' if m < 0 else 'bottom', fontsize=5.3)
    ax.set_ylabel('Mean stage-adjusted log2FC')
    ax.set_title('Gene-set means: only F4 BH-significant', fontweight='bold')
    ax.set_ylim(min(means) - 1.2, 1.0); ax.tick_params(labelsize=6)

    # E: volcano — mean log2FC vs BH significance for the four v3 gene sets
    ax = fig.add_subplot(gsp[1, 1:]); plabel(ax, 'E')
    order = ['F1', 'F2', 'F4', 'F6']
    vmean = [float(gs[gs.gene_set == f].obs_mean_log2FC.iloc[0]) for f in order]
    vbh   = [float(gs[gs.gene_set == f].bh_adj_p.iloc[0]) for f in order]
    vneg  = [-np.log10(p) for p in vbh]
    viewlab = ['F1 (METH)', 'F2 (RNA)', 'F4 (RNA)', 'F6 (METH)']
    # Label offsets kept above the y=0 axis and clear of the BH dashed line;
    # a light box makes any line crossing fully legible.
    # F1/F2 points are close in x: push labels apart horizontally.
    offs = {'F1': (-32, 14), 'F2': (26, 14), 'F4': (8, 9), 'F6': (-6, 12)}
    for f, m, p, nl, lab in zip(order, vmean, vbh, vneg, viewlab):
        col = C_SIG if p < 0.05 else C_NS
        ax.scatter(m, nl, s=70 if p < 0.05 else 42, color=col,
                   edgecolor='black', lw=0.5, zorder=3)
        ax.annotate('%s\nmean %.2f\nBH=%.4f' % (lab, m, p), (m, nl),
                    fontsize=5.4, color=col,
                    fontweight='bold' if p < 0.05 else 'normal',
                    xytext=offs[f], textcoords='offset points',
                    ha='center' if f != 'F4' else 'left',
                    bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                              edgecolor='none', alpha=0.72))
    ax.axhline(-np.log10(0.05), color=C_SIG, ls='--', lw=1)
    ax.text(min(vmean)+0.05, -np.log10(0.05)+0.06, 'BH=0.05',
            color=C_SIG, fontsize=5.3)
    ax.axvline(0, color='gray', lw=0.6)
    ax.set_xlabel('Mean stage-adjusted log2FC (PA vs IVF)')
    ax.set_ylabel('−log10(BH-adjusted P)')
    ax.set_ylim(-0.15, max(vneg)*1.35+0.4)
    ax.set_xlim(min(vmean)-1.2, max(vmean)+1.2)
    ax.set_title('Gene-set volcano: only F4 crosses BH threshold\n'
                 '(non-significance does not establish equivalence)',
                 fontweight='bold', fontsize=7.4)
    ax.tick_params(labelsize=6)

    save(fig, 'Fig5_geneset_v3')
    print('[Fig5] panels: A F4 -3.52 12zeros / B F1 top8 / C gene LFC heatmap / D four-set means / E framework NS')


# ======================================================================
# Fig8 — CpG v3（A-D）
# ======================================================================
def build_fig8():
    print('[Fig8] CpG v3 descriptive ...')
    t1 = pd.read_csv(os.path.join(MF, 'Table_S1_cpg_stats_v3.csv'))
    with open(os.path.join(MF, 'cpg_v3_metrics.json'), encoding='utf-8') as fh:
        metrics = json.load(fh)
    v3 = metrics['v3']
    # v3 gene order from fact sheet top8 first then remaining
    top8_present = [g for g in TOP8 if g in set(t1.gene_name)]
    rest = [g for g in t1.gene_name if g not in TOP8]
    order = top8_present + rest

    fig, axes = plt.subplots(2, 2, figsize=(7.6, 6.4))
    axes = axes.flatten()

    # A: all genes vs v3 F1 (swapped from C) — NS three tests
    ax = axes[0]; plabel(ax, 'A')
    labels = ['F1\n(n=43)', 'Genome-wide\n(n=34,151)', 'GV-expressed\nbg', 'Expr/length\nmatched bg']
    medians = [85.3, 31.5, 69.8, 73.4]
    cols = [C_SIG, C_NS, '#4DAF4A', '#984EA3']
    bars = ax.bar(range(4), medians, color=cols, edgecolor='black', lw=0.5, width=0.6)
    for b, v in zip(bars, medians):
        ax.text(b.get_x()+b.get_width()/2, v+1.5, '%.1f' % v, ha='center', fontsize=6)
    ax.set_xticks(range(4)); ax.set_xticklabels(labels, fontsize=5.5)
    ax.set_ylabel('Median informative CpGs per gene')
    ax.set_title('F1 vs backgrounds — matched & GV-restricted NS', fontweight='bold')
    ax.text(0.02, 0.95, 'MWU P=0.837; matched perm P=0.262; density P=0.945 (all NS)',
            transform=ax.transAxes, fontsize=5.3, va='top', color='#333333')
    ax.set_ylim(0, 100); ax.tick_params(labelsize=6)

    # B: CGmap files with >=1 informative CpG per gene
    ax = axes[1]; plabel(ax, 'B')
    sv = t1.set_index('gene_name').loc[order, 'samples_with_data'].values
    ax.bar(range(len(order)), sv, color=C_METH, edgecolor='black', lw=0.4, width=0.8)
    ax.axhline(44, color='gray', ls='--', lw=0.8)
    ax.set_xticks([]); ax.set_xlabel('F1 genes (44)')
    ax.set_ylabel('CGmap files with ≥1 CpG (of 44)')
    ax.set_ylim(0, 50)
    ax.set_title('Per-gene detection across 44 CGmap files', fontweight='bold')
    ax.tick_params(labelsize=6)

    # C: histogram informative CpG sites per gene (swapped from A)
    ax = axes[2]; plabel(ax, 'C')
    vals = t1.mean_informative_CpGs_per_gene_1x.values
    ax.hist(vals, bins=15, color=C_RNA, edgecolor='black', lw=0.5)
    ax.axvline(np.median(vals), color=C_SIG, ls='--', lw=1.2)
    ax.text(0.98, 0.92, 'median=85.3 (IQR 24.9–121.6)\n43/44 F1 genes with data',
            transform=ax.transAxes, ha='right', va='top', fontsize=5.5, color='#333333')
    ax.set_xlabel('Informative CpGs per gene (mean across CGmap files)')
    ax.set_ylabel('Number of genes')
    ax.set_title('Informative promoter CpGs (TSS ±2 kb)', fontweight='bold')
    ax.tick_params(labelsize=6)

    # D: per-gene informative CpG counts for v3 F1
    ax = axes[3]; plabel(ax, 'D')
    pc = t1.set_index('gene_name').loc[order, 'mean_informative_CpGs_per_gene_1x'].values
    hc = [C_SIG if g in TOP8 else '#4DAF4A' for g in order]
    ax.bar(range(len(order)), pc, color=hc, edgecolor='black', lw=0.35, width=0.8)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=4.3, rotation=90)
    ax.set_ylabel('Informative CpGs (mean)')
    ax.set_title('Per-gene counts (red=top8; range 1.3–278.4)', fontweight='bold', fontsize=7.5)
    ax.tick_params(labelsize=5)

    fig.text(0.5, 0.008,
             'Descriptive, permissive threshold (≥1 read/CpG); does not validate per-site methylation. '
             'Background sensitivity: genome-wide P=0.0022 vs GV-expression-restricted P=0.837.',
             ha='center', fontsize=5.6, color='#555555')

    fig.tight_layout(rect=[0, 0.035, 1, 1])
    save(fig, 'Fig8_cpg_v3')
    print('[Fig8] panels: A F1 vs bg NS / B CGmap detection / C histogram / D per-gene (43 genes)')


BUILDERS = {'fig1': build_fig1, 'fig2': build_fig2, 'fig3': build_fig3,
            'fig4': build_fig4, 'fig5': build_fig5, 'fig8': build_fig8}

if __name__ == '__main__':
    targets = [a.lower() for a in sys.argv[1:]] or list(BUILDERS)
    failed = []
    for t in targets:
        try:
            BUILDERS[t]()
        except Exception as e:
            failed.append(t)
            print('[FAIL] %s: %s' % (t, e))
            traceback.print_exc()
    print('\nDONE. failed=%s' % (failed if failed else 'none'))
    print('Output dir:', OUT)
