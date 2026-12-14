#!/usr/bin/env python
"""重绘 Fig 9（Waddington optimal-transport），用含 GSE164812 的 m5_ot 数据。

数据源：m5_ot_vivo_fate.csv（in_vivo E0-E8 细胞的 fate entropy + UMAP）
        m5_ot_displacement.csv（in_vivo/IVF/PA 的 RMS 发育位移，逐细胞）
逻辑与 rebuild_supp_svgs_real.py 的 Waddington 部分一致。

B 面板（2026-12-14 Pass Z11I）：面板画三样东西，均值口径不变
--------------------------------------------------------------
  1. 每个被 profiling 的细胞一个点（抖动 ±0.08，条件横向错位 ±0.18）；
  2. 条件均值与连接线；
  3. 95% bootstrap 区间：重抽样单位 = 胚胎（IVF/PA）或供体（in vivo），
     2,000 次、seed 42、百分位法；只在独立单位 ≥3 的组画。
     8-cell 两组各只有 1 枚胚胎、in vivo E1 只有 1 个供体、E2 有 2 个供体，
     这些组的区间是退化量，故只画个体细胞（图注已写明）。

单位归属：in vivo 的 cell 记成 `E3_17`，序号是 meta[vivo_mask] 里该 stage 的第 i 个
细胞（Harmony 表索引顺序与元数据逐行相同）；IVF/PA 的 donor 字段自带
「期别-cell-胚胎-细胞」编号（`IVF 2-cell-1-2` = 胚胎 1 的第 2 个细胞），
取 `-cell-` 后第一段作胚胎号。逐期 3/3/3/1 枚胚胎，10 枚一组，与正文自洽。
"""
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'Arial',
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
})

P = "E:/Workbuddy/2026-07-27-11-58-27/data/processed"
OUT = "E:/Workbuddy/2026-07-27-11-58-27/manuscript/submission/figures"

COLORS = {'in_vivo': '#1f77b4', 'IVF': '#ff7f0e', 'PA': '#2ca02c'}

fate = pd.read_csv(f"{P}/m5_ot_vivo_fate.csv")
disp = pd.read_csv(f"{P}/m5_ot_displacement.csv")
meta = pd.read_csv(f"{P}/m2_metadata_with_gse164812.csv", index_col=0)

# ---- 独立单位（胚胎 / 供体）：用于 bootstrap 区间 ----------------
unit = []
for cond, stage, cell in zip(disp['condition'], disp['stage'], disp['cell']):
    if cond == 'in_vivo':
        i = int(str(cell).split('_')[1])
        idx = meta.index[(meta['condition'] == 'in_vivo') & (meta['stage'] == stage)]
        unit.append(meta.loc[idx[i], 'donor'])
    else:
        don = str(meta.loc[cell, 'donor'])
        mm = re.search(r'-cell-(\d+)(?:-(\d+))?$', don)
        assert mm, f'donor coding unexpected: {don}'
        unit.append(f'{cond}-emb{mm.group(1)}')
disp['unit'] = unit

NBOOT, SEED, MIN_UNITS = 2000, 42, 3

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
ax = axes[0]
sc = ax.scatter(fate['UMAP1'], fate['UMAP2'], c=fate['fate_entropy'],
                cmap='viridis', s=6, alpha=0.6)
ax.set_xlabel('UMAP1'); ax.set_ylabel('UMAP2'); ax.set_title('Fate entropy')
plt.colorbar(sc, ax=ax, label='entropy', shrink=0.8)

# Pairing is explicit. GSE168106 encodes oocyte=E0, zygote=E1, 2-cell=E2,
# 4-cell and 8-cell=E3, early/late morula=E4/E5 (Zhi et al. 2022, Cell Res),
# so 4C and 8C both have the E3 reference and E4/E5 are morula, not
# cleavage-stage equivalents. Deriving the x axis from groupby order silently
# produced the wrong labels once the stage names were changed.
# The panel is labelled RMS distance: displacement is the RMS Euclidean
# distance to the paired in vivo stage in Harmony space, not a transport cost.
PAIRS = [('1C', 'E1'), ('2C', 'E2'), ('4C', 'E3'), ('8C', 'E3')]
OFF = {'in_vivo': -0.18, 'IVF': 0.0, 'PA': 0.18}

groups, means, ci = {}, {}, {}
for vitro, atlas in PAIRS:
    for cond in ('IVF', 'PA'):
        g = disp[(disp['condition'] == cond) & (disp['stage'] == vitro)]
        groups[(cond, vitro)], means[(cond, vitro)] = g, g['displacement'].mean()
    g = disp[(disp['condition'] == 'in_vivo') & (disp['ref_stage'] == atlas)]
    groups[('in_vivo', vitro)], means[('in_vivo', vitro)] = g, g['displacement'].mean()

rng = np.random.default_rng(SEED)
for k, g in groups.items():
    vals = g['displacement'].to_numpy()
    um = np.array([vals[g['unit'].to_numpy() == u].mean() for u in np.unique(g['unit'])])
    if len(um) >= MIN_UNITS:
        draws = [rng.choice(um, size=len(um), replace=True).mean() for _ in range(NBOOT)]
        ci[k] = tuple(np.percentile(draws, [2.5, 97.5]))
    else:
        ci[k] = None

ax = axes[1]
jrng = np.random.default_rng(SEED)
for cond in ('in_vivo', 'IVF', 'PA'):
    xs = np.array([i + OFF[cond] for i in range(len(PAIRS))])
    ys = np.array([means[(cond, v)] for v, _ in PAIRS])
    s_pt, a_pt = (6.0, 0.28) if cond == 'in_vivo' else (9.0, 0.40)
    for x, y, (v, _) in zip(xs, ys, PAIRS):
        if ci[(cond, v)] is not None:
            lo, hi = ci[(cond, v)]
            ax.errorbar([x], [y], yerr=[[y - lo], [hi - y]], fmt='none',
                        ecolor=COLORS[cond], elinewidth=0.7, capsize=2,
                        capthick=0.7, alpha=0.9, zorder=2)
    for x, (v, _) in zip(xs, PAIRS):
        vals = groups[(cond, v)]['displacement'].to_numpy()
        jit = np.clip(jrng.normal(0.0, 0.04, size=len(vals)), -0.08, 0.08)
        ax.scatter(np.full(len(vals), x) + jit, vals, s=s_pt, color=COLORS[cond],
                   alpha=a_pt, linewidths=0, zorder=1)
    ax.plot(xs, ys, '-', color=COLORS[cond], linewidth=1.1, alpha=0.8, zorder=3)
    ax.scatter(xs, ys, s=30, color=COLORS[cond], edgecolor='white', linewidth=0.6,
               zorder=4, label=cond)
ax.set_xticks(range(len(PAIRS)))
ax.set_xticklabels([f'{v}\n({a})' for v, a in PAIRS], fontsize=7)
ax.set_ylabel('RMS distance (a.u.)'); ax.set_title('Harmony space'); ax.legend(fontsize=7)

# --- panel labels A/B (bold, top-left, white bbox) ---
for ch, a in zip('AB', axes):
    a.text(0.01, 0.97, ch, transform=a.transAxes, fontsize=12, fontweight='bold',
           va='top', ha='left', zorder=20,
           bbox=dict(boxstyle='square,pad=0.18', facecolor='white',
                     edgecolor='none', alpha=0.85))

os.makedirs(OUT, exist_ok=True)
fig.savefig(f"{OUT}/Fig9_waddington_ot.png", dpi=300, bbox_inches='tight')
fig.savefig(f"{OUT}/Fig9_waddington_ot.svg", format='svg', bbox_inches='tight')
fig.savefig(f"{OUT}/Fig9_waddington_ot.pdf", format='pdf', bbox_inches='tight')
plt.close()
print("done: Fig9_waddington_ot.{png,svg,pdf}")
