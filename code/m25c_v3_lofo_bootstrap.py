#!/usr/bin/env python
"""v3 atlas 投影的 LOFO / bootstrap 敏感性分析（重算执行者）。

背景：MOFA v2→v3 修正后重算下游。基于团队负责人已生成的 v3 投影：
  data/processed/m4_mofa/m25_v3_atlas_projection_rna.csv   (829 cells x F1-F7 + stage)
  data/processed/m4_mofa/m25_v3_atlas_projection_meth.csv
  data/processed/m4_mofa/m25_v3_stage_mean_{rna,meth}.csv   (11 stages 均值，用于交叉核对)

对每个因子（F1-F7 全部）做：
  (a) leave-one-stage-out Spearman 敏感性（pseudobulk 口径：每个 stage 取细胞均值，
      11 stages，逐次丢掉一个 stage 重算 rho；报告 max|delta| 及触发 stage）；
  (b) bootstrap 95% CI：每个 stage 内有放回重采样细胞（5000 次，seed=42），
      重算 stage-mean 与 stage 顺序的 Spearman rho，取 2.5%/97.5% 分位数。

逻辑同 reviewer_fix_lo_stage.py / verify_trajectory_bootstrap_ci.py，但：
  - 输入改为 v3 投影（不触碰 v2 的 mzt_trajectory_projection.csv）；
  - 因子全覆盖 F1-F7（v2 脚本只做 F1/F3/F4/F6）；
  - 固定 seed=42、向量化（同 verify_trajectory_bootstrap_ci.py）；
  - 输出全部 _v3 命名，不覆盖任何 v2 产物。

输出（均在 data/processed/m4_mofa/lo_dataset/）：
  lo_stage_sensitivity_v3.csv          lo_stage_sensitivity_v3_meth.csv
  trajectory_bootstrap_ci_v3.csv       trajectory_bootstrap_ci_v3_meth.csv
  lofo_bootstrap_summary_v3.csv        （一页汇总，便于报告）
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

import os
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

warnings.filterwarnings('ignore')

BASE = _arch_base('E:/Workbuddy/2026-07-27-11-58-27/data/processed')
MF = os.path.join(BASE, 'm4_mofa')
OUT = os.path.join(MF, 'lo_dataset')
os.makedirs(OUT, exist_ok=True)

FCOLS = [f'F{i}' for i in range(1, 8)]
STAGE_ORDER = ['E0', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'E8', 'E9', 'E10']
N_BOOT = 5000
SEED = 42

SPECS = [
    ('m25_v3_atlas_projection_rna.csv',  'RNA',  'm25_v3_stage_mean_rna.csv',
     'lo_stage_sensitivity_v3.csv',      'trajectory_bootstrap_ci_v3.csv'),
    ('m25_v3_atlas_projection_meth.csv', 'METH', 'm25_v3_stage_mean_meth.csv',
     'lo_stage_sensitivity_v3_meth.csv', 'trajectory_bootstrap_ci_v3_meth.csv'),
]


def analyze(proj_file, tag, stage_mean_file):
    """对单个 v3 投影文件做 LOFO + bootstrap，返回 (lo_df, boot_df)。"""
    proj = pd.read_csv(os.path.join(MF, proj_file), index_col=0)
    proj['stage'] = proj['stage'].astype(str)

    missing = [c for c in FCOLS + ['stage'] if c not in proj.columns]
    if missing:
        raise ValueError(f'{proj_file}: 缺少列 {missing}')

    present = [s for s in STAGE_ORDER if (proj['stage'] == s).any()]
    groups = {s: proj.loc[proj['stage'] == s, FCOLS].values for s in present}
    print(f'\n=== {tag}: {len(proj)} cells ===')
    print(f'  stages present ({len(present)}): {present}')
    print(f'  cells/stage: { {s: len(groups[s]) for s in present} }')

    # 交叉核对：从投影重算的 stage mean 与团队负责人给的 stage_mean 文件是否一致
    sm_file = os.path.join(MF, stage_mean_file)
    if os.path.exists(sm_file):
        ref = pd.read_csv(sm_file).set_index('stage')[FCOLS]
        max_diff = 0.0
        for s in present:
            if s in ref.index:
                max_diff = max(max_diff, float(np.max(np.abs(groups[s].mean(axis=0) - ref.loc[s].values))))
        print(f'  stage-mean 交叉核对: max|diff| vs {stage_mean_file} = {max_diff:.3e}')

    # ---- full pseudobulk rho ----
    stage_means = np.vstack([groups[s].mean(axis=0) for s in present])
    ords_full = np.arange(len(present))
    full_rho = {}
    for k, fc in enumerate(FCOLS):
        r, p = spearmanr(ords_full, stage_means[:, k])
        full_rho[fc] = (float(r), float(p))

    # ---- (a) Leave-one-stage-out ----
    lo_rows = []
    for drop in STAGE_ORDER:
        remain = [s for s in present if s != drop]
        if len(remain) < 5:
            continue
        for k, fc in enumerate(FCOLS):
            means = np.array([groups[s][:, k].mean() for s in remain])
            r, p = spearmanr(np.arange(len(remain)), means)
            lo_rows.append({
                'assay': tag, 'factor': fc, 'dropped_stage': drop,
                'full_rho': full_rho[fc][0], 'lo_rho': float(r),
                'delta': float(r - full_rho[fc][0]), 'lo_p': float(p),
                'n_stages': len(remain),
            })
    lo_df = pd.DataFrame(lo_rows)

    # 每因子 max|delta| 及触发 stage（写回每行，便于单表查阅）
    max_abs, max_stage = {}, {}
    for fc in FCOLS:
        sub = lo_df[lo_df['factor'] == fc]
        imax = sub['delta'].abs().idxmax()
        max_abs[fc] = float(abs(sub.loc[imax, 'delta']))
        max_stage[fc] = sub.loc[imax, 'dropped_stage']
    lo_df['max_abs_delta'] = lo_df['factor'].map(max_abs)
    lo_df['max_delta_dropped_stage'] = lo_df['factor'].map(max_stage)

    # ---- (b) Bootstrap 95% CI ----
    rng = np.random.default_rng(SEED)
    boot = {fc: np.zeros(N_BOOT) for fc in FCOLS}
    # 预抽取每组的元素个数，循环内直接用整数索引
    group_len = {s: len(groups[s]) for s in present}
    for i in range(N_BOOT):
        sm = np.vstack([
            groups[s][rng.integers(0, group_len[s], group_len[s])].mean(axis=0)
            for s in present
        ])
        o = np.arange(len(present))
        for k, fc in enumerate(FCOLS):
            boot[fc][i], _ = spearmanr(o, sm[:, k])

    boot_rows = []
    for fc in FCOLS:
        v = boot[fc]
        boot_rows.append({
            'assay': tag, 'factor': fc,
            'full_rho': full_rho[fc][0], 'full_p': full_rho[fc][1],
            'median_rho': float(np.median(v)),
            'ci_lo': float(np.percentile(v, 2.5)),
            'ci_hi': float(np.percentile(v, 97.5)),
            'n_boot': N_BOOT, 'seed': SEED,
            'n_cells': len(proj), 'n_stages': len(present),
        })
    boot_df = pd.DataFrame(boot_rows)

    print('\n  LOFO max|delta| 与 bootstrap CI（F1-F7 全覆盖）:')
    for _, r in boot_df.iterrows():
        fc = r['factor']
        print(f'    {fc}: full={r["full_rho"]:+.3f}  '
              f'max|delta|={max_abs[fc]:.3f} (drop {max_stage[fc]})  '
              f'CI=[{r["ci_lo"]:+.3f},{r["ci_hi"]:+.3f}]')
    return lo_df, boot_df


def main():
    all_lo, all_boot = [], []
    for proj_file, tag, sm_file, lo_name, ci_name in SPECS:
        lo_df, boot_df = analyze(proj_file, tag, sm_file)
        all_lo.append(lo_df)
        all_boot.append(boot_df)
        lo_df.to_csv(os.path.join(OUT, lo_name), index=False)
        boot_df.to_csv(os.path.join(OUT, ci_name), index=False)
        print(f'  -> saved {OUT}/{lo_name}  ({len(lo_df)} rows)')
        print(f'  -> saved {OUT}/{ci_name}')

    lo_all = pd.concat(all_lo, ignore_index=True)
    boot_all = pd.concat(all_boot, ignore_index=True)

    # 一页汇总：每 assay x factor 的 full rho / LOFO 最大偏差 / bootstrap CI
    summary = boot_all.merge(
        lo_all.groupby(['assay', 'factor']).agg(
            lofo_max_abs_delta=('max_abs_delta', 'first'),
            lofo_max_drop_stage=('max_delta_dropped_stage', 'first'),
            n_lofo_rows=('delta', 'size'),
        ).reset_index(),
        on=['assay', 'factor'], how='left',
    )
    summary = summary[[
        'assay', 'factor', 'full_rho', 'full_p',
        'lofo_max_abs_delta', 'lofo_max_drop_stage',
        'median_rho', 'ci_lo', 'ci_hi', 'n_boot', 'seed',
        'n_cells', 'n_stages', 'n_lofo_rows',
    ]].sort_values(['assay', 'factor']).reset_index(drop=True)
    summary.to_csv(os.path.join(OUT, 'lofo_bootstrap_summary_v3.csv'), index=False)
    print(f'\n  -> saved {OUT}/lofo_bootstrap_summary_v3.csv')

    print('\n=== 重点因子 ===')
    for assay, factor in [('RNA', 'F4'), ('METH', 'F6')]:
        r = summary[(summary['assay'] == assay) & (summary['factor'] == factor)].iloc[0]
        print(f'  {factor}-{assay}: full_rho={r["full_rho"]:+.4f}  '
              f'bootstrap 95%CI=[{r["ci_lo"]:+.4f},{r["ci_hi"]:+.4f}]  '
              f'LOFO max|delta|={r["lofo_max_abs_delta"]:.4f} '
              f'(drop {r["lofo_max_drop_stage"]})')
    print('\nDONE m25c_v3')


if __name__ == '__main__':
    main()
