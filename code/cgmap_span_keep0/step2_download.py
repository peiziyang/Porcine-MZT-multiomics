#!/usr/bin/env python
"""STEP 2 - fetch the 33 needed .CGmap.gz members out of the 64 GB tar.

For each sample listed in data/sample_list.csv:
  * skip if cgmap_tmp/<name> already has the expected size,
  * otherwise download the exact byte range from out/tar_index.csv,
  * resume a partial *.part file instead of restarting,
  * optionally delete the file after aggregation (--clean-after).

Usage
  python step2_download.py --workers 4
  python step2_download.py --workers 1 --only AF3_51
  python step2_download.py --check          # report what is present / missing
"""
import argparse
import csv
import os
import sys
import threading
import time
import urllib.request

import config as C

LOCK = threading.Lock()
_print_lock = threading.Lock()


def log(msg):
    with _print_lock:
        print(msg, flush=True)


def read_samples():
    with open(C.SAMPLES) as f:
        return list(csv.DictReader(f))


def read_index():
    if not os.path.exists(C.TAR_INDEX):
        raise SystemExit("out/tar_index.csv missing - run step1_tar_index.py first")
    with open(C.TAR_INDEX) as f:
        return {r["name"]: (int(r["offset"]), int(r["size"])) for r in csv.DictReader(f)}


def human(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024:
            return f"{n:.1f}{unit}"
        n /= 1024
    return f"{n:.1f}TB"


def fetch_range(url, start, end, dst, chunk=8 << 20, retries=6):
    """Download bytes [start, end] into dst, resuming from whatever is on disk."""
    expect = end - start + 1
    for attempt in range(retries):
        have = os.path.getsize(dst) if os.path.exists(dst) else 0
        if have >= expect:
            return
        s = start + have
        try:
            req = urllib.request.Request(url, headers={
                "Range": f"bytes={s}-{end}",
                "User-Agent": "Mozilla/5.0 (compatible; mzt-recompute/1.0)",
            })
            with urllib.request.urlopen(req, timeout=180) as r, open(dst, "ab") as out:
                while True:
                    buf = r.read(chunk)
                    if not buf:
                        break
                    out.write(buf)
            return
        except Exception as e:                                   # noqa: BLE001
            log(f"    retry {attempt + 1}/{retries} at byte {s:,}: {type(e).__name__}: {e}")
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"giving up on {dst}")


def one(sample, index, keep):
    name = sample["cgmap_name"]
    dst = os.path.join(C.TMP, name)
    part = dst + ".part"
    if name not in index:
        log(f"  !! {name} not in tar index - skipping")
        return False
    offset, size = index[name]
    if os.path.exists(dst) and os.path.getsize(dst) == size:
        log(f"  ok  {sample['cell']:8s} already present ({human(size)})")
        return True
    t0 = time.time()
    fetch_range(C.TAR_URL, offset, offset + size - 1, part)
    if os.path.getsize(part) != size:
        log(f"  !! {name} size mismatch: {os.path.getsize(part)} != {size}")
        return False
    os.replace(part, dst)
    dt = time.time() - t0
    log(f"  dl  {sample['cell']:8s} {human(size):>8s} in {dt:6.0f}s "
        f"({human(size / max(dt, 1e-9))}/s)")
    if not keep:
        os.remove(dst)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--only", default=None, help="single cell id, e.g. AF3_51")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--keep", action="store_true", help="keep .CGmap.gz after download")
    a = ap.parse_args()

    samples = read_samples()
    if a.only:
        samples = [s for s in samples if s["cell"] == a.only]

    if a.check:
        index = read_index()
        present = missing = 0
        for s in samples:
            p = os.path.join(C.TMP, s["cgmap_name"])
            if os.path.exists(p) and os.path.getsize(p) == index[s["cgmap_name"]][1]:
                present += 1
            else:
                missing += 1
        print(f"present {present} / {len(samples)}   missing {missing}")
        return

    index = read_index()
    log(f"[step2] {len(samples)} samples, {a.workers} workers -> {C.TMP}")
    todo = list(samples)
    failures = []

    def worker(wid):
        while True:
            with LOCK:
                if not todo:
                    return
                s = todo.pop(0)
            try:
                if not one(s, index, a.keep):
                    failures.append(s["cell"])
            except Exception as e:                               # noqa: BLE001
                log(f"  !! {s['cell']} failed: {type(e).__name__}: {e}")
                failures.append(s["cell"])

    threads = [threading.Thread(target=worker, args=(i,), daemon=True)
               for i in range(max(1, a.workers))]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    if failures:
        log(f"[step2] FAILED for: {sorted(set(failures))}")
        sys.exit(1)
    log("[step2] all samples present")


if __name__ == "__main__":
    main()
