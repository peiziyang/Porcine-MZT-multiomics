#!/usr/bin/env python
"""STEP 3 - aggregate one CGmap file onto gene spans.

Reimplementation of the published step
    m11_cgmap_to_mofa_v6.py:  awk '$4=="CG"{print $1"\t"$3"\t"$3+1"\t"$6}'
                              bedtools map -a genes.bed -b cpg.bed -c 4 -o mean -null 0
i.e. **unweighted mean of the per-site methylation level over all CG sites inside
the gene interval**, no coverage filter, no zero dropping.

CGmap columns (8, verified arithmetically in the 2026-12-03 audit):
    1 chrom | 2 nucleotide | 3 position | 4 context | 5 dinucleotide
    6 methylation_level (mC/C) | 7 mC_reads | 8 total_reads

Two interval conventions are computed in the same pass because the boundary is
ambiguous in the deposited code:
    A: start <= pos <= end      (what data/genespan.bed.gz now encodes)
    B: start <  pos <= end      (BED half-open reading)
STEP 4 picks whichever reproduces the published matrix; no re-download needed.

IMPORTANT (v2, 2026-12-12): data/genespan.bed.gz is now built as
[start-1, end-1] from the 1-based GTF coordinates.  bedtools was fed
`cat gene.bed | awk '{print $1"\t"$4-1"\t"$5}'` and CpG sites as
`$3"\t"$3+1`, so the overlap test it actually performs is
`start-1 <= P <= end-1` for the 1-based CGmap position P.  Writing the GTF
coordinates verbatim (v1) shifted every interval one base downstream and was
the sole cause of the NOT EXACT verdict (12 % of entries, |d|*n pinned to
0-1 = single-site signature).

Output: out/span/<cell>.csv  with columns
    gene_id, gene_name, chrom, n_A, sum_A, cov_A, n_B, sum_B

Usage
    python step3_aggregate.py --cell AF1_85
    python step3_aggregate.py --all --workers 4
"""
import argparse
import csv
import gzip
import os
import sys
import time
from collections import defaultdict

import numpy as np

import config as C

FLUSH_AT = 4_000_000          # positions buffered before a vectorised flush
CG_TOKEN = "\tCG\t"           # fast pre-filter; a CHG/CHH line can never contain it


# ---------------------------------------------------------------- gene index
def load_spans():
    per_chrom = defaultdict(list)
    with gzip.open(C.GENESPAN, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            per_chrom[p[0]].append((int(p[1]), int(p[2]), p[3], p[4]))

    index = {}
    for chrom, genes in per_chrom.items():
        genes.sort(key=lambda x: x[0])
        n = len(genes)
        starts = np.fromiter((g[0] for g in genes), dtype=np.int64, count=n)
        ends = np.fromiter((g[1] for g in genes), dtype=np.int64, count=n)
        gids = [g[2] for g in genes]
        gnames = [g[3] for g in genes]

        # cluster of mutually overlapping genes: a position can only hit genes
        # inside its own cluster, so the per-position search stays tiny.
        cl_s, cl_e, cl_0, cl_1 = [], [], [], []
        i = 0
        while i < n:
            j = i
            cur_end = ends[i]
            while j + 1 < n and starts[j + 1] <= cur_end:
                j += 1
                cur_end = max(cur_end, ends[j])
            cl_s.append(int(starts[i]))
            cl_e.append(int(cur_end))
            cl_0.append(i)
            cl_1.append(j + 1)
            i = j + 1

        index[chrom] = dict(
            starts=starts, ends=ends, gids=gids, gnames=gnames,
            cl_s=np.array(cl_s, dtype=np.int64),
            cl_e=np.array(cl_e, dtype=np.int64),
            cl_0=np.array(cl_0, dtype=np.int64),
            cl_1=np.array(cl_1, dtype=np.int64),
            n=n,
        )

    flat = []
    for chrom in sorted(index):
        base = len(flat)
        index[chrom]["base"] = base
        flat.extend((chrom, g, gn) for g, gn in
                    zip(index[chrom]["gids"], index[chrom]["gnames"]))
    return index, flat


def resolve_chrom(cg_chrom, index):
    """CGmap chrom naming vs GTF chrom naming - try the common spellings.

    Two discrepancies actually occur in GSE235729:
      * gene-level scaffolds are named `AEMK02000127.1` in the GTF while the
        CGmap may carry `AEMK02000127` (or vice versa) -> try the version suffix
        both ways.  Missing this silently drops ~311 unplaced contigs.
      * `chr1` vs `1`, and `M` vs `MT`.
    """
    if cg_chrom in index:
        return cg_chrom
    bare = cg_chrom[3:] if cg_chrom.lower().startswith("chr") else cg_chrom
    if bare in index:
        return bare
    if "chr" + bare in index:
        return "chr" + bare
    u = bare.upper()
    for cand in (u, u.replace("M", "MT")):
        if cand in index:
            return cand
    # scaffold version suffix, both directions
    if "." in u:
        head = u.rsplit(".", 1)[0]
        if head in index:
            return head
    else:
        for suf in (".1", ".2"):
            if u + suf in index:
                return u + suf
    return None


# ---------------------------------------------------------------- aggregation
def aggregate(cgmap_path, cell, index, flat):
    ng = len(flat)

    sA = np.zeros(ng, dtype=np.float64)
    nA = np.zeros(ng, dtype=np.int64)
    cA = np.zeros(ng, dtype=np.float64)
    sB = np.zeros(ng, dtype=np.float64)
    nB = np.zeros(ng, dtype=np.int64)

    stats = dict(lines=0, cg_lines=0, cov0_lines=0, mapped=0, short_lines=0,
                 unmapped_chroms=set())

    buf_pos, buf_rat, buf_cov = [], [], []
    cur_chrom = None

    def flush(chrom):
        nonlocal buf_pos, buf_rat, buf_cov
        if not buf_pos or chrom is None:
            buf_pos, buf_rat, buf_cov = [], [], []
            return
        d = index[chrom]
        pos = np.fromiter(buf_pos, dtype=np.int64, count=len(buf_pos))
        rat = np.fromiter(buf_rat, dtype=np.float64, count=len(buf_rat))
        cov = np.fromiter(buf_cov, dtype=np.float64, count=len(buf_cov))
        buf_pos, buf_rat, buf_cov = [], [], []

        order = np.argsort(pos, kind="stable")
        pos, rat, cov = pos[order], rat[order], cov[order]

        k = np.searchsorted(d["cl_s"], pos, side="right") - 1
        ok = k >= 0
        if not ok.any():
            return
        kk = np.clip(k, 0, len(d["cl_s"]) - 1)
        ok &= pos <= d["cl_e"][kk]
        pos, rat, cov, kk = pos[ok], rat[ok], cov[ok], kk[ok]
        stats["mapped"] += int(len(pos))
        if len(pos) == 0:
            return

        # kk is non-decreasing (pos sorted, cl_s sorted) -> slice per cluster
        cut = np.flatnonzero(np.diff(kk)) + 1
        seg_a = np.concatenate(([0], cut))
        seg_b = np.concatenate((cut, [len(kk)]))
        starts, ends, base = d["starts"], d["ends"], d["base"]
        for a, b in zip(seg_a, seg_b):
            kx = int(kk[a])
            pp, rr, cc = pos[a:b], rat[a:b], cov[a:b]
            for gj in range(int(d["cl_0"][kx]), int(d["cl_1"][kx])):
                m = (pp >= starts[gj]) & (pp <= ends[gj])
                if not m.any():
                    continue
                gi = base + gj
                sA[gi] += rr[m].sum()
                nA[gi] += int(m.sum())
                cA[gi] += cc[m].sum()
                mb = m & (pp > starts[gj])
                if mb.any():
                    sB[gi] += rr[mb].sum()
                    nB[gi] += int(mb.sum())

    t0 = time.time()
    cur_row = None
    mapped_chrom = None
    with gzip.open(cgmap_path, "rt") as f:
        for line in f:
            stats["lines"] += 1
            if CG_TOKEN not in line:
                continue
            p = line.split("\t")
            if len(p) < 8:
                stats["short_lines"] += 1
                continue
            if p[3] != "CG":
                continue
            stats["cg_lines"] += 1
            chrom_raw = p[0]
            if chrom_raw != cur_row:
                flush(mapped_chrom)
                cur_row = chrom_raw
                mapped_chrom = resolve_chrom(chrom_raw, index)
                if mapped_chrom is None:
                    stats["unmapped_chroms"].add(chrom_raw)
            if mapped_chrom is None:
                continue
            try:
                pos = int(p[2])
                rat = float(p[5])
                cov = float(p[7])
            except ValueError:
                continue
            if cov < 1:
                stats["cov0_lines"] += 1
            buf_pos.append(pos)
            buf_rat.append(rat)
            buf_cov.append(cov)
            if len(buf_pos) >= FLUSH_AT:
                flush(mapped_chrom)
    flush(mapped_chrom)

    # NaN means "no CpG in the interval" - kept as missing, never as 0
    with np.errstate(invalid="ignore", divide="ignore"):
        meanA = np.where(nA > 0, sA / np.maximum(nA, 1), np.nan)
        meanB = np.where(nB > 0, sB / np.maximum(nB, 1), np.nan)
        meancov = np.where(nA > 0, cA / np.maximum(nA, 1), np.nan)

    os.makedirs(os.path.join(C.OUT, "span"), exist_ok=True)
    dst = os.path.join(C.OUT, "span", f"{cell}.csv")
    with open(dst, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene_id", "gene_name", "chrom", "n_A", "mean_A", "meancov_A",
                    "n_B", "mean_B"])
        for gi in range(ng):
            if nA[gi] == 0:
                continue
            chrom, gid, gname = flat[gi]
            w.writerow([gid, gname, chrom, int(nA[gi]), f"{meanA[gi]:.10f}",
                        f"{meancov[gi]:.2f}", int(nB[gi]), f"{meanB[gi]:.10f}"])

    dt = time.time() - t0
    print(f"[step3] {cell:8s} lines={stats['lines']:,} CG={stats['cg_lines']:,} "
          f"cov0={stats['cov0_lines']:,} mapped={stats['mapped']:,} "
          f"genes={int((nA > 0).sum()):,} ({dt:.0f}s)", flush=True)
    if stats["unmapped_chroms"]:
        bad = sorted(stats["unmapped_chroms"])[:8]
        print(f"[step3]   !! {len(stats['unmapped_chroms'])} unmapped contigs, e.g. {bad}",
              flush=True)
    return stats


# ---------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell")
    ap.add_argument("--file")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()

    index, flat = load_spans()
    print(f"[step3] gene index: {len(flat):,} genes on {len(index)} contigs", flush=True)

    if a.all:
        with open(C.SAMPLES) as f:
            samples = list(csv.DictReader(f))
        jobs = [(s["cell"], os.path.join(C.TMP, s["cgmap_name"])) for s in samples]
    elif a.cell:
        if a.file:
            jobs = [(a.cell, a.file)]
        else:
            import glob
            hit = glob.glob(os.path.join(C.TMP, f"*_{a.cell}.CGmap.gz"))
            if not hit:
                raise SystemExit(f"no CGmap file for {a.cell} in {C.TMP}")
            jobs = [(a.cell, hit[0])]
    else:
        ap.error("give --cell or --all")

    absent = [c for c, p in jobs if not os.path.exists(p)]
    jobs = [(c, p) for c, p in jobs if os.path.exists(p)]
    if absent:
        print(f"[step3] !! {len(absent)} samples have no local CGmap: {absent}", flush=True)
    done = {os.path.splitext(f)[0] for f in os.listdir(os.path.join(C.OUT, "span"))} \
        if os.path.isdir(os.path.join(C.OUT, "span")) else set()
    jobs = [(c, p) for c, p in jobs if c not in done]
    print(f"[step3] {len(jobs)} files to aggregate", flush=True)

    if a.workers <= 1:
        for c, p in jobs:
            aggregate(p, c, index, flat)
        return

    from multiprocessing import Pool
    with Pool(a.workers) as pool:
        pool.starmap(aggregate, [(p, c, index, flat) for c, p in jobs])


if __name__ == "__main__":
    main()
