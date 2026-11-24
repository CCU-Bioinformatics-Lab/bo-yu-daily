#!/usr/bin/env python3
"""Candidate somatic SNVs from the HG008 single cells alone, and their cell x site calls.

A site is a candidate when 3..MAX_CELLS cells call it and no cell reports a gnomAD AF > 0.
Germline removal against the normal BAM is the next step (hg008_sc_normal_filter.py).

Usage:
  python3 -I tools/hg008_sc_candidate_matrix.py SITE_COUNTS.tsv.gz CALLS_DIR OUT_DIR [MAX_CELLS] [N_PROC]
Outputs (OUT_DIR):
  candidates.tsv      chrom, pos, ref, alt, n_cells
  cand_calls.tsv.gz   cell, chrom, pos, alt_reads, depth, qual for each call at a candidate
"""
import gzip
import os
import sys
from multiprocessing import Pool

SITES = {}


def scan(path):
    cell = os.path.basename(path).split(".")[0]
    calls, gnomad = [], set()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, p, r, a, gt, ar, dp, q, g = line.rstrip("\n").split("\t")
            key = (c, int(p), r, a)
            if key not in SITES:
                continue
            if g not in (".", "", "0") and float(g) > 0:
                gnomad.add(key)
            calls.append((cell, c, int(p), ar, dp, q))
    return calls, gnomad


def main():
    counts, calls_dir, out_dir = sys.argv[1:4]
    max_cells = int(sys.argv[4]) if len(sys.argv) > 4 else 116
    n_proc = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    os.makedirs(out_dir, exist_ok=True)
    with gzip.open(counts, "rt") as fh:
        for line in fh:
            c, p, r, a, n = line.split()
            if 3 <= int(n) <= max_cells:
                SITES[(c, int(p), r, a)] = int(n)
    files = sorted(os.path.join(calls_dir, f) for f in os.listdir(calls_dir) if f.endswith(".tsv.gz"))
    with Pool(n_proc) as pool:
        res = pool.map(scan, files)
    gnomad = set().union(*(g for _, g in res))
    keep = {k for k in SITES if k not in gnomad}
    print(f"sites 3..{max_cells} cells: {len(SITES)}; with gnomAD AF>0: {len(gnomad)}; kept: {len(keep)}")
    with open(os.path.join(out_dir, "candidates.tsv"), "w") as fh:
        fh.write("chrom\tpos\tref\talt\tn_cells\n")
        for k in sorted(keep, key=lambda k: (k[0], k[1])):
            fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{SITES[k]}\n")
    keep_pos = {(k[0], k[1]) for k in keep}
    with gzip.open(os.path.join(out_dir, "cand_calls.tsv.gz"), "wt") as fh:
        fh.write("cell\tchrom\tpos\talt_reads\tdepth\tqual\n")
        for calls, _ in res:
            for cell, c, p, ar, dp, q in calls:
                if (c, p) in keep_pos:
                    fh.write(f"{cell}\t{c}\t{p}\t{ar}\t{dp}\t{q}\n")


if __name__ == "__main__":
    main()
