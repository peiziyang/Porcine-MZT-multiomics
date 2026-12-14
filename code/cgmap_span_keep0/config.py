#!/usr/bin/env python
"""Shared configuration for the CGmap -> gene-span recompute handoff package.

Every path is relative to the package root, which can be relocated freely
(set the environment variable MZT_PKG to override, used for smoke tests).
"""
import os

PKG = os.environ.get("MZT_PKG") or os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(PKG, "data")
OUT = os.path.join(PKG, "out")
LOGS = os.path.join(PKG, "logs")
TMP = os.path.join(PKG, "cgmap_tmp")          # downloaded .CGmap.gz live here, deleted after use

for _d in (OUT, LOGS, TMP):
    os.makedirs(_d, exist_ok=True)

# ---- GEO source: GSE235729_RAW.tar -------------------------------------
# 64 GB archive; single members are NOT exposed as separate files, but the
# server honours HTTP Range requests, so each sample is fetched by byte range.
TAR_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235729/"
           "suppl/GSE235729_RAW.tar")
TAR_SIZE = 67925899776          # bytes, verified 2026-12-03
TAR_INDEX = os.path.join(OUT, "tar_index.csv")

# ---- reference inputs ---------------------------------------------------
GENESPAN = os.path.join(DATA, "genespan.bed.gz")       # 35,682 Ensembl gene spans (v113 GTF)
SAMPLES = os.path.join(DATA, "sample_list.csv")        # 33 samples needed
RNA_VIEW = os.path.join(DATA, "rna_view_for_mofa.csv")         # 32 cells x 2,552 genes
METH_VIEW_PUB = os.path.join(DATA, "meth_view_for_mofa.csv")   # published METH view (32 x 2,552)
IDMAP = os.path.join(DATA, "_recovered_id_map.csv")
METH_MATRIX_PUB = os.path.join(DATA, "methylation_matrix.csv") # published span matrix (33 x 34,990)
DESEQ2 = os.path.join(DATA, "deseq2_IVFvsPA.csv")

# ---- MOFA+ hyper-parameters, identical to m13b_mofa_v3_fixed.py --------
MOFA_FACTORS = int(os.environ.get("MOFA_FACTORS", 7))
MOFA_ITERS = int(os.environ.get("MOFA_ITERS", 1000))
MOFA_SEED = 42
MOFA_CONVERGENCE = "medium"     # do not change: published fit used "medium"

# ---- permutation -------------------------------------------------------
N_PERM = int(os.environ.get("N_PERM", 10000))
PERM_SEED = 42
