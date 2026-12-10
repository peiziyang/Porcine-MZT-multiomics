#!/usr/bin/env python
"""M20b: Label-permutation significance test for the XGBoost follicle-stage
classifier (Reviewer 1.15 / audit-response M4).

Protocol identical to m20 (LOO-CV, XGBoost n_estimators=100, max_depth=3,
learning_rate=0.1, seed=42), but labels are permuted before each run.
Empirical p = (1 + #{permuted accuracy >= observed}) / (1 + n_perm).

Output: data/processed/m4_mofa/classifier_permutation_test/
  permutation_accuracies.csv, permutation_summary.csv, ANALYSIS_REPORT.md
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

import os, time
import numpy as np
import pandas as pd
from multiprocessing import Pool

BASE = _arch_base("E:/Workbuddy/2026-07-27-11-58-27/data/processed")
MFA = f"{BASE}/m4_mofa"
OUT = f"{MFA}/classifier_permutation_test"
os.makedirs(OUT, exist_ok=True)

N_PERM = 600
N_JOBS = 6

# globals set via Pool initializer (Windows spawn: workers re-import module)
_G = {}

def _init_worker(X, y):
    _G["X"] = X
    _G["y"] = y

def loo_accuracy(X, y, seed):
    import xgboost as xgb
    from sklearn.model_selection import LeaveOneOut
    acc_n = 0
    for train_idx, test_idx in LeaveOneOut().split(X):
        classes = np.unique(y[train_idx])
        y_enc = np.searchsorted(classes, y[train_idx])
        model = xgb.XGBClassifier(
            n_estimators=100, max_depth=3, learning_rate=0.1,
            objective="multi:softprob", num_class=len(classes),
            random_state=seed, verbosity=0, n_jobs=1,
        )
        model.fit(X[train_idx], y_enc)
        pred = classes[model.predict(X[test_idx])[0]]
        if pred == y[test_idx[0]]:
            acc_n += 1
    return acc_n / len(y)

def run_perm(perm):
    y = _G["y"]
    return loo_accuracy(_G["X"], y[perm], 42)

if __name__ == "__main__":
    rna = pd.read_csv(f"{MFA}/rna_view_for_mofa.csv", index_col=0)
    meta = pd.read_csv(f"{BASE}/m2_metadata.csv")
    donor_map = meta.set_index("cell")["donor"].to_dict()
    cells = rna.index.tolist()
    X = rna.values.astype(np.float32)
    y = np.array([donor_map[c] for c in cells])
    uniq, counts = np.unique(y, return_counts=True)
    print(f"X {X.shape}; classes {list(zip(uniq.tolist(), counts.tolist()))}", flush=True)

    t0 = time.time()
    obs = loo_accuracy(X, y, 42)
    print(f"Observed LOO accuracy: {obs*100:.1f}%  ({time.time()-t0:.1f}s per full LOO)", flush=True)

    rng = np.random.default_rng(42)
    perms = [rng.permutation(len(y)) for _ in range(N_PERM)]

    t0 = time.time()
    accs = []
    with Pool(N_JOBS, initializer=_init_worker, initargs=(X, y)) as pool:
        for i, a in enumerate(pool.imap_unordered(run_perm, perms)):
            accs.append(a)
            if (i + 1) % 50 == 0:
                el = time.time() - t0
                print(f"  {i+1}/{N_PERM} perms, {el:.0f}s, mean perm acc {np.mean(accs)*100:.1f}%", flush=True)
    accs = np.array(accs)
    print(f"Total permutation time: {time.time()-t0:.0f}s", flush=True)

    p = (1 + np.sum(accs >= obs)) / (1 + len(accs))
    pd.DataFrame({"perm_index": np.arange(1, len(accs) + 1), "loo_accuracy": accs}).to_csv(
        f"{OUT}/permutation_accuracies.csv", index=False)
    summary = pd.DataFrame([{
        "observed_loo_accuracy": obs,
        "n_classes": len(uniq),
        "chance_level_balanced": 1.0 / len(uniq),
        "n_perm": len(accs),
        "perm_mean_acc": float(accs.mean()),
        "perm_p95_acc": float(np.percentile(accs, 95)),
        "perm_max_acc": float(accs.max()),
        "empirical_p_one_sided": p,
        "seed": 42,
    }])
    summary.to_csv(f"{OUT}/permutation_summary.csv", index=False)
    print(f"\nObserved {obs*100:.1f}% vs permuted mean {accs.mean()*100:.1f}% "
          f"(95th pct {np.percentile(accs,95)*100:.1f}%, max {accs.max()*100:.1f}%); "
          f"empirical p = {p:.4f}", flush=True)
    print("DONE")
