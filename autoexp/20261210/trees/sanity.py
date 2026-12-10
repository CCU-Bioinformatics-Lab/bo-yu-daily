#!/usr/bin/env python3
"""Sanity summary of the real tree tables + reproduction of earlier numbers.

Usage: python3 -I autoexp/20261210/trees/sanity.py <tree_dir>   (writes <tree_dir>/sanity_*.tsv, prints a summary)
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path


def nbin(n):
    return str(n) if n <= 5 else ("6-8" if n <= 8 else ("9-15" if n <= 15 else "16+"))


def main():
    d = Path(sys.argv[1])
    T = list(csv.DictReader(open(d / "tumors.tsv"), delimiter="\t"))
    out = []
    print("dataset\tall\tpass\tN_median\tN_dist(pass)")
    for ds in dict.fromkeys(r["dataset"] for r in T):
        rs = [r for r in T if r["dataset"] == ds]
        ps = [r for r in rs if r["pass_filter"] == "1"]
        ns = sorted(int(r["N"]) for r in ps if r["N"])
        dist = Counter(nbin(n) for n in ns)
        med = ns[len(ns) // 2] if ns else "NA"
        order = ["1", "2", "3", "4", "5", "6-8", "9-15", "16+"]
        print(f"{ds}\t{len(rs)}\t{len(ps)}\t{med}\t" + " ".join(f"{k}:{dist[k]}" for k in order if dist[k]))
        by = defaultdict(Counter)
        for r in ps:
            if r["shape_class"]:
                by[nbin(int(r["N"]))][r["shape_class"]] += 1
        for k in order:
            c = by.get(k)
            if not c:
                continue
            n = sum(c.values())
            out.append(dict(dataset=ds, N=k, n=n, linear=c["linear"], mixed=c["mixed"], star=c["star"],
                            frac_linear=round(c["linear"] / n, 3), frac_mixed=round(c["mixed"] / n, 3),
                            frac_star=round(c["star"] / n, 3)))
    with open(d / "sanity_shape_by_N.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    print("\n== reproductions")
    # TCGA N=3 linear: earlier analysis = 122/1125 (filters as tools/truncal_vs_treeshape.py; all types)
    tc = [r for r in T if r["dataset"] == "TCGA_Raynaud2018" and r["pass_filter"] == "1" and r["N"] == "3"]
    print("TCGA N=3 linear:", sum(r["shape_class"] == "linear" for r in tc), "/", len(tc), "(expected 122/1125)")
    tx = [r for r in T if r["dataset"] == "TRACERx421" and r["pass_filter"] == "1"]
    t3 = [r for r in tx if r["N"] == "3"]
    print("TRACERx N=3 linear:", sum(r["shape_class"] == "linear" for r in t3), "/", len(t3), "(expected 5/18)")
    t5 = [r for r in tx if r["N"] == "5"]
    c = Counter(r["max_depth"] for r in t5)
    print("TRACERx N=5 depth:", {k: f"{v}/{len(t5)}={v / len(t5):.2f}" for k, v in sorted(c.items())},
          "(expected 2/3/4 = 0.73/0.23/0.03, 22/7/1 of 30)")


if __name__ == "__main__":
    main()
