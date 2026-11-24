#!/usr/bin/env python3
"""Extract every non-reference SNV call from the 119 HG008 PTA single-cell VCFs.

No clone information is used: this is the first step of building a tree from the
single cells alone.

Usage:
  python3 -I tools/hg008_sc_extract_calls.py SC_VCF_DIR OUT_DIR [N_PROC]
Outputs (OUT_DIR): <cell>.tsv.gz with chrom, pos, ref, alt, gt, alt_reads, depth, qual, gnomad_af
for biallelic SNVs on chr1-22, X with GT not 0/0 or missing.
"""
import os
import re
import subprocess
import sys
from multiprocessing import Pool

CHROMS = ",".join([f"chr{i}" for i in range(1, 23)] + ["chrX"])


def run(args):
    vcf, out_dir = args
    cell = re.search(r"(SC\d+)-Z\d+", os.path.basename(vcf)).group(1)
    out = os.path.join(out_dir, f"{cell}.tsv.gz")
    if os.path.exists(out):
        return cell
    cmd = (f"bcftools view -r {CHROMS} -m2 -M2 -v snps -i 'GT!=\"0/0\" && GT!=\"./.\"' {vcf} -Ou | "
           f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT\\t%AD\\t%DP]\\t%QUAL\\t%INFO/GNOMAD_AF\\n' | "
           f"awk -F'\\t' 'BEGIN{{OFS=\"\\t\"}}{{split($6,a,\",\"); print $1,$2,$3,$4,$5,a[2],$7,$8,$9}}' | "
           f"gzip -1 > {out}.tmp && mv {out}.tmp {out}")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    return cell


def main():
    vcf_dir, out_dir = sys.argv[1:3]
    n_proc = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    os.makedirs(out_dir, exist_ok=True)
    vcfs = sorted(os.path.join(vcf_dir, f) for f in os.listdir(vcf_dir) if f.endswith(".vcf.gz"))
    with Pool(n_proc) as pool:
        for i, cell in enumerate(pool.imap_unordered(run, [(v, out_dir) for v in vcfs]), 1):
            print(i, cell, flush=True)


if __name__ == "__main__":
    main()
