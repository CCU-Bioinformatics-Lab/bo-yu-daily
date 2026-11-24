#!/usr/bin/env python3
"""Remove germline sites from single-cell candidates using the HG008 normal PacBio BAM.

For each candidate (chrom, pos, alt), count reads (MAPQ >= 20, BQ >= 20) in the normal BAM
with bcftools mpileup, in chunks of CHUNK sites. A site passes when the normal has
depth >= MIN_DP and at most MAX_ALT alt reads.
(First version used pysam count_coverage per site; it wrote ~10k of 497k sites in 30 min.)

Usage:
  python3 tools/hg008_sc_normal_filter.py CANDIDATES.tsv NORMAL.bam REF.fasta OUT.tsv [N_PROC]
Output: candidates.tsv columns + n_dp, n_alt, pass
"""
import csv
import os
import subprocess
import sys
import tempfile
from multiprocessing import Pool

MIN_DP, MAX_ALT = 20, 1
CHUNK = 5000


def pileup(args):
    chrom, positions, bam, ref, tmp, tag = args
    reg = os.path.join(tmp, f"{chrom}_{tag}.reg")
    with open(reg, "w") as fh:
        for p in sorted(positions):
            fh.write(f"{chrom}\t{p}\n")
    cmd = (f"bcftools mpileup -f {ref} -R {reg} -q 20 -Q 20 -d 1000 -a FORMAT/AD,FORMAT/DP "
           f"--ignore-RG -Ou {bam} | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%AD]\\n'")
    out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True,
                         executable="/bin/bash").stdout
    res = {}
    for line in out.splitlines():
        pos, r, alts, ad = line.split("\t")
        alts = [a for a in alts.split(",")]
        ad = [int(x) for x in ad.split(",")]
        res[int(pos)] = (dict(zip(alts, ad[1:])), sum(ad))
    return chrom, res



def main():
    cand, bam, ref, out = sys.argv[1:5]
    n_proc = int(sys.argv[5]) if len(sys.argv) > 5 else 60
    with open(cand) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_chrom = {}
    for r in rows:
        by_chrom.setdefault(r["chrom"], set()).add(int(r["pos"]))
    with tempfile.TemporaryDirectory() as tmp, Pool(n_proc) as pool:
        jobs = []
        for c, ps in by_chrom.items():
            ps = sorted(ps)
            jobs += [(c, ps[i:i + CHUNK], bam, ref, tmp, i) for i in range(0, len(ps), CHUNK)]
        got = {}
        for c, res in pool.imap_unordered(pileup, jobs):
            got.setdefault(c, {}).update(res)
    with open(out, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) + ["n_dp", "n_alt", "pass"], delimiter="\t")
        w.writeheader()
        for r in rows:
            alt_ad, dp = got[r["chrom"]].get(int(r["pos"]), ({}, 0))
            na = alt_ad.get(r["alt"], 0)
            w.writerow({**r, "n_dp": dp, "n_alt": na, "pass": int(dp >= MIN_DP and na <= MAX_ALT)})


if __name__ == "__main__":
    main()
