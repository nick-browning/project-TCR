#!/usr/bin/env python3
"""Work out which of two FASTQs is the 10x R1 read.

R1 starts with a 16 bp cell barcode, so most of its reads match one of the 10x
barcode whitelists shipped with Cell Ranger. R2 is cDNA, so almost none of it does.

Usage:  detect_r1.py <whitelist_dir> <fastq_a.gz> <fastq_b.gz>
Prints: <r1>\t<r2>\t<whitelist>\t<hit_rate_a>\t<hit_rate_b>
Exit:   0 = confident call, 1 = ambiguous (the caller should not rename)
"""
import gzip
import itertools
import os
import sys

BC_LEN = 16          # 10x cell barcode length
SKIP = 10_000        # ignore these first reads
N_READS = 20_000     # reads sampled from each FASTQ
MIN_HIT = 0.30       # R1 must match the whitelist at least this often...
MIN_RATIO = 5.0      # ...and at least this many times more often than the other file

# 16 bp whitelists in Cell Ranger's barcodes/ directory, one per 10x chemistry.
# The ones under translation/ are the feature-barcoding barcodes for 3' v3/v4.
WHITELISTS = [
    "737K-august-2016.txt",                      # 3' v2, 5' v1/v2
    "3M-5pgex-jan-2023.txt.gz",                  # 5' v3
    "3M-february-2018_TRU.txt.gz",               # 3' v3 GEX
    "translation/3M-february-2018_NXT.txt.gz",   # 3' v3 feature barcoding
    "3M-3pgex-may-2023_TRU.txt.gz",              # 3' v4 GEX
    "translation/3M-3pgex-may-2023_NXT.txt.gz",  # 3' v4 feature barcoding
]


def open_text(path):
    """Open a plain or gzipped text file."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def first_16bp(fastq):
    """First 16 bp of reads SKIP .. SKIP+N_READS (every 4th line, from line 2, is a sequence)."""
    with open_text(fastq) as fh:
        #
        seqs = itertools.islice(fh, 1, None, 4)
        return [s[:BC_LEN] for s in itertools.islice(seqs, SKIP, SKIP + N_READS)]


wl_dir, fq_a, fq_b = sys.argv[1:4]

# 1. Sample the would-be barcodes from both files.
bcs_a, bcs_b = first_16bp(fq_a), first_16bp(fq_b)
sampled = set(bcs_a) | set(bcs_b)

# 2. For each whitelist, find the fraction of each file's reads that match it.
#    Only the matching whitelist entries are kept, so memory stays small even
#    though the whitelists have millions of entries. Keep the best-matching list.
best = None   # (best rate, whitelist name, rate_a, rate_b)
for name in WHITELISTS:
    path = os.path.join(wl_dir, name)
    if not os.path.exists(path):      # not every Cell Ranger version has every list
        continue
    with open_text(path) as fh:
        hits = {line[:BC_LEN] for line in fh if line[:BC_LEN] in sampled}
    rate_a = sum(b in hits for b in bcs_a) / max(len(bcs_a), 1)
    rate_b = sum(b in hits for b in bcs_b) / max(len(bcs_b), 1)
    if best is None or max(rate_a, rate_b) > best[0]:
        best = (max(rate_a, rate_b), name, rate_a, rate_b)

if best is None:
    sys.exit(f"no whitelists found in {wl_dir}")

# 3. The file that matches more often is R1. Print the call either way, so the
#    caller can log it, but only exit 0 if R1 clearly beats R2.
_, wl, rate_a, rate_b = best
r1, r2 = (fq_a, fq_b) if rate_a >= rate_b else (fq_b, fq_a)
print(f"{r1}\t{r2}\t{wl}\t{rate_a:.3f}\t{rate_b:.3f}")

hi, lo = max(rate_a, rate_b), min(rate_a, rate_b)
sys.exit(0 if hi >= MIN_HIT and hi >= MIN_RATIO * max(lo, 1e-3) else 1)
