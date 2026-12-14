#!/usr/bin/env python
"""STEP 1 - build an index of the members inside GSE235729_RAW.tar.

The archive is 64 GB and NCBI does not expose its members as individual files,
but the server honours HTTP Range requests. A tar member is described by a
512-byte header; consecutive members are separated by the file payload padded to
a 512-byte boundary. Reading only the headers therefore costs ~50 tiny requests
instead of 64 GB.

Output: out/tar_index.csv   (name, offset, size)
"""
import csv
import os
import sys
import time
import urllib.request

import config as C

BLOCK = 512


def read_range(url, start, length, retries=5):
    end = start + length - 1
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={
                "Range": f"bytes={start}-{end}",
                "User-Agent": "Mozilla/5.0 (compatible; mzt-recompute/1.0)",
            })
            with urllib.request.urlopen(req, timeout=120) as r:
                code = r.getcode()
                data = r.read()
            if code in (200, 206):
                return data
            last = f"HTTP {code}"
        except Exception as e:                                  # noqa: BLE001
            last = f"{type(e).__name__}: {e}"
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"range {start}-{end} failed: {last}")


def parse_header(b):
    """Return (name, size) from a raw 512-byte tar header, or (None, 0) at EOF."""
    if len(b) < BLOCK or b.strip(b"\0") == b"":
        return None, 0
    name = b[0:100].split(b"\0")[0].decode("utf-8", "replace")
    prefix = b[345:500].split(b"\0")[0].decode("utf-8", "replace")   # GNU/ustar long-name prefix
    if prefix:
        name = f"{prefix}/{name}"
    raw = b[124:136].split(b"\0")[0].strip()
    try:
        size = int(raw or b"0", 8)
    except ValueError:
        size = 0
    return name, size


def main():
    if os.path.exists(C.TAR_INDEX):
        with open(C.TAR_INDEX) as f:
            print(f"[step1] index already present: {C.TAR_INDEX} "
                  f"({sum(1 for _ in f) - 1} members) - delete it to rebuild")
        return

    print(f"[step1] walking tar headers of {C.TAR_URL}", flush=True)
    offset = 0
    rows = []
    while offset < C.TAR_SIZE:
        hdr = read_range(C.TAR_URL, offset, BLOCK)
        name, size = parse_header(hdr)
        if name is None:
            print(f"[step1] end-of-archive marker at {offset}", flush=True)
            break
        if size == 0 and not name:
            break
        rows.append({"name": name, "offset": offset, "size": size})
        print(f"  [{len(rows):2d}] {name:38s} offset={offset:>14,d} size={size:>14,d}",
              flush=True)
        offset += BLOCK + ((size + BLOCK - 1) // BLOCK) * BLOCK

    with open(C.TAR_INDEX, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "offset", "size"])
        w.writeheader()
        w.writerows(rows)
    total = sum(r["size"] for r in rows)
    print(f"[step1] {len(rows)} members, payload {total / 1e9:.1f} GB -> {C.TAR_INDEX}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:                                       # noqa: BLE001
        print(f"[step1] FAILED: {type(e).__name__}: {e}", file=sys.stderr)
        raise
