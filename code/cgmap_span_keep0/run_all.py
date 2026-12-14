#!/usr/bin/env python
"""One-command driver: download -> aggregate -> delete, then the statistics.

Each worker owns one sample at a time: it fetches that member out of the 64 GB
GEO tar, aggregates it onto gene spans, and deletes the .CGmap.gz immediately, so
peak disk use is (workers x file size) - about 4 GB with the default of 3 - not
the full 40 GB.

    python run_all.py                    # full pipeline, 3 parallel workers
    python run_all.py --workers 6
    python run_all.py --skip-download    # reuse files already in cgmap_tmp/
    python run_all.py --from-step 4      # statistics only (data already aggregated)

Steps can still be run one by one (see README.md); this driver just chains them.
"""
import argparse
import csv
import os
import subprocess
import sys
import time

import config as C


def log(m):
    print(f"[run_all {time.strftime('%H:%M:%S')}] {m}", flush=True)


def sh(args):
    log("$ " + " ".join(args))
    r = subprocess.run([sys.executable] + args, cwd=C.PKG)
    if r.returncode != 0:
        raise SystemExit(f"step failed: {args} -> exit {r.returncode}")


# ------------------------------------------------------------------ workers
_W = {}


def _init_worker(skip_download):
    import step2_download as d
    import step3_aggregate as a
    index, flat = a.load_spans()
    _W.update(dl=d, agg=a, index=index, flat=flat, skip=skip_download,
              tar=d.read_index())


def _one(job):
    cell, name = job
    dl, agg = _W["dl"], _W["agg"]
    path = os.path.join(C.TMP, name)
    sample = {"cell": cell, "cgmap_name": name}
    if _W["skip"]:
        if not os.path.exists(path):
            return (cell, "missing", 0.0)
    else:
        ok = dl.one(sample, _W["tar"], keep=True)
        if not ok:
            return (cell, "download failed", 0.0)
    t0 = time.time()
    try:
        agg.aggregate(path, cell, _W["index"], _W["flat"])
    finally:
        if os.path.exists(path):
            os.remove(path)
    return (cell, "ok", time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--from-step", type=int, default=1)
    ap.add_argument("--to-step", type=int, default=7)
    a = ap.parse_args()

    def want(n):
        return a.from_step <= n <= a.to_step

    if want(1):
        sh(["step1_tar_index.py"])

    if want(2) or want(3):
        with open(C.SAMPLES) as f:
            samples = list(csv.DictReader(f))
        jobs = [(s["cell"], s["cgmap_name"]) for s in samples]
        done = set()
        sp = os.path.join(C.OUT, "span")
        if os.path.isdir(sp):
            done = {f[:-4] for f in os.listdir(sp) if f.endswith(".csv")}
        jobs = [j for j in jobs if j[0] not in done]
        log(f"{len(jobs)} samples to process, {a.workers} workers")

        from multiprocessing import Pool
        with Pool(a.workers, initializer=_init_worker, initargs=(a.skip_download,)) as pool:
            for cell, state, dt_ in pool.imap_unordered(_one, jobs):
                log(f"  {cell:8s} {state} ({dt_:.0f}s)")

    if want(4):
        sh(["step4_assemble_validate.py"])
    if want(5):
        try:
            import mofapy2                                              # noqa: F401
        except ImportError:
            log("!! mofapy2 missing - skipping step 5/6. Install with:")
            log("   pip install mofapy2 -i https://pypi.tuna.tsinghua.edu.cn/simple")
            return
        sh(["step5_mofa_span.py"])
    if want(6):
        sh(["step6_perm_span.py"])
    if want(7):
        sh(["step7_report.py"])
    log("done - send back out/ (and out/REPORT.md)")


if __name__ == "__main__":
    main()
