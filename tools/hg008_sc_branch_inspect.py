#!/usr/bin/env python3
"""Inspect single-cell site-group branches (hg008_sc_group_tree.py): what are their sites?

For each branch id given: carrier overlap with the other branches, chromosome spread, substitution types,
per-call alt reads / depth / QUAL / VAF in carrier cells, normal-BAM depth, bulk tumor PacBio alt reads,
and whether any of the 8 clones calls the site (snv_patterns.tsv).

Usage:
  python3 tools/hg008_sc_branch_inspect.py BRANCHES.tsv GROUPS_REAL.tsv CAND_CALLS.tsv.gz NORMAL_FILTER.tsv \
      SNV_PATTERNS.tsv TUMOR.bam REF.fasta OUT_DIR ID [ID ...]
Outputs (OUT_DIR): <id>_sites.tsv (per site), summary printed.
"""
import collections
import csv
import gzip
import os
import statistics as st
import subprocess
import sys
import tempfile


def tumor_counts(bam, ref, sites):
    with tempfile.NamedTemporaryFile("w", suffix=".reg", delete=False) as fh:
        for c, p in sorted(sites, key=lambda x: (x[0], x[1])):
            fh.write(f"{c}\t{p}\n")
        reg = fh.name
    out = subprocess.run(f"bcftools mpileup -f {ref} -R {reg} -q 20 -Q 20 -d 2000 -a FORMAT/AD --ignore-RG -Ou {bam}"
                         f" | bcftools query -f '%CHROM\\t%POS\\t%ALT[\\t%AD]\\n'", shell=True, capture_output=True,
                         text=True, check=True, executable="/bin/bash").stdout
    os.unlink(reg)
    res = {}
    for line in out.splitlines():
        c, p, alts, ad = line.split("\t")
        ad = [int(x) for x in ad.split(",")]
        res[(c, int(p))] = (dict(zip(alts.split(","), ad[1:])), sum(ad))
    return res


def main():
    br, grp, calls, nf, pat, bam, ref, out = sys.argv[1:9]
    ids = sys.argv[9:]
    os.makedirs(out, exist_ok=True)
    B = {r["id"]: r for r in csv.DictReader(open(br), delimiter="\t")}
    G = {r["group"]: r for r in csv.DictReader(open(grp), delimiter="\t")}
    tree = [b for b in B.values() if b["status"] == "tree"]
    pattern = {(r["chrom"], int(r["pos"]), r["alt"]): r["pattern"] for r in csv.DictReader(open(pat), delimiter="\t")}
    normal = {(r["chrom"], int(r["pos"])): r for r in csv.DictReader(open(nf), delimiter="\t")}

    want = {}
    for i in ids:
        sites = []
        for g in B[i]["merged"].split(","):
            sites += G[g]["sites"].split(",")
        want[i] = [(s.split(":")[0], int(s.split(":")[1]), s.split(":")[2], s.split(":")[3]) for s in sites]
    allpos = {(c, p) for v in want.values() for c, p, _, _ in v}
    per = collections.defaultdict(dict)        # (c, p) -> cell -> (alt, dp, qual)
    with gzip.open(calls, "rt") as fh:
        next(fh)
        for line in fh:
            cell, c, p, a, d, q = line.rstrip("\n").split("\t")
            k = (c, int(p))
            if k in allpos:
                per[k][cell] = (int(a) if a.isdigit() else 0, int(d) if d.isdigit() else 0, float(q))
    tum = tumor_counts(bam, ref, allpos)

    for i in ids:
        cells = set(B[i]["carriers"].split(","))
        print(f"\n=== {i}: {len(want[i])} sites, {len(cells)} carrier cells")
        for b in tree:
            o = cells & set(b["carriers"].split(","))
            if b["id"] != i:
                print(f"  overlap with {b['id']} ({b['n_cells']} cells): {len(o)}")
        chroms = collections.Counter(c for c, _, _, _ in want[i])
        print("  chromosomes:", ", ".join(f"{c}:{n}" for c, n in chroms.most_common(8)))
        sub = collections.Counter()
        for _, _, r, a in want[i]:
            k = r + ">" + a
            comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
            if r in "GA":
                k = comp[r] + ">" + comp[a]
            sub[k] += 1
        print("  substitutions:", ", ".join(f"{k}:{n}" for k, n in sub.most_common()))
        rows, alts, vafs, quals, ndps, talts, tvafs, inclone = [], [], [], [], [], [], [], 0
        for c, p, r, a in want[i]:
            cc = [v for cell, v in per[(c, p)].items() if cell in cells]
            alt_m = st.median(v[0] for v in cc) if cc else 0
            vaf_m = st.median(v[0] / v[1] for v in cc if v[1]) if cc else 0
            q_m = st.median(v[2] for v in cc) if cc else 0
            ta, td = tum.get((c, p), ({}, 0))
            ta = ta.get(a, 0)
            pt = pattern.get((c, p, a), "")
            inclone += bool(pt)
            nd = normal[(c, p)]
            alts.append(alt_m); vafs.append(vaf_m); quals.append(q_m); ndps.append(int(nd["n_dp"]))
            talts.append(ta); tvafs.append(ta / td if td else 0)
            rows.append((c, p, r, a, len(per[(c, p)]), len(cc), alt_m, f"{vaf_m:.2f}", q_m, nd["n_dp"], nd["n_alt"],
                         ta, td, pt))
        print(f"  per site (median over sites of the median over carrier cells): alt reads {st.median(alts)}, "
              f"VAF {st.median(vafs):.2f}, QUAL {st.median(quals):.1f}")
        print(f"  normal depth median {st.median(ndps)}; bulk tumor: sites with alt >= 2 reads "
              f"{sum(t >= 2 for t in talts)}/{len(talts)}, median VAF {st.median(tvafs):.3f}")
        print(f"  called by any of the 8 clones: {inclone}/{len(want[i])}")
        with open(os.path.join(out, f"{i}_sites.tsv"), "w") as fh:
            fh.write("chrom\tpos\tref\talt\tn_cells_called\tn_carriers_called\tcarrier_alt_med\tcarrier_vaf_med\t"
                     "carrier_qual_med\tnormal_dp\tnormal_alt\ttumor_alt\ttumor_dp\tclone_pattern\n")
            for r in sorted(rows):
                fh.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
