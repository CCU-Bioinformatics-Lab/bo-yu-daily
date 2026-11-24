#!/usr/bin/env python3
"""Compare the single-cell tree (hg008_sc_tree_build.py) with the 8-clone reference tree.

Clone data is used only here, after the single-cell tree is fixed.
  A. sc -> clones: for each sc clade, the clone pattern of its specific sites
     (snv_patterns.tsv = any clone DeepSomatic PASS call; snv_classes = reference-tree class).
  B. clones -> sc: for each reference-tree SNV class/pattern, where its sites land in the
     single-cell data: not a candidate, removed by a filter, or specific to which sc clade.

Usage:
  python3 tools/hg008_sc_tree_compare.py SC_TREE_DIR NORMAL_FILTER.tsv SITE_COUNTS.tsv.gz \
      SNV_PATTERNS.tsv SNV_CLASSES.tsv OUT_DIR
Outputs (OUT_DIR): sc_to_clone.tsv, clone_to_sc.tsv
"""
import collections
import csv
import gzip
import os
import sys


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    tdir, nf, counts, pat_path, cls_path, out = sys.argv[1:7]
    os.makedirs(out, exist_ok=True)
    pattern = {(r["chrom"], int(r["pos"]), r["alt"]): r["pattern"] for r in read_tsv(pat_path)}
    klass = {(r["chrom"], int(r["pos"]), r["alt"]): (r["pattern"], r["class"]) for r in read_tsv(cls_path)}
    clades = {r["clade"]: r for r in read_tsv(os.path.join(tdir, "clades.tsv"))}
    site_clade = collections.defaultdict(list)
    for r in read_tsv(os.path.join(tdir, "clade_sites.tsv")):
        site_clade[(r["chrom"], int(r["pos"]), r["alt"])].append(r["clade"])

    # A
    with open(os.path.join(out, "sc_to_clone.tsv"), "w") as fh:
        fh.write("clade\tn_cells\tsupport\tn_sites\tn_in_any_clone\ttop_patterns\n")
        per = collections.defaultdict(collections.Counter)
        for key, cl in site_clade.items():
            for c in cl:
                per[c][pattern.get(key, "none")] += 1
        for c, r in clades.items():
            cnt = per[c]
            tot = sum(cnt.values())
            top = "; ".join(f"{p}:{n}" for p, n in cnt.most_common(6))
            fh.write(f"{c}\t{r['n_cells']}\t{r['support']}\t{tot}\t{tot - cnt['none']}\t{top}\n")

    # B
    ncell = {}
    with gzip.open(counts, "rt") as fh:
        for line in fh:
            c, p, _, a, n = line.split()
            k = (c, int(p), a)
            if k in klass:
                ncell[k] = int(n)
    nf_pass = {}
    for r in read_tsv(nf):
        k = (r["chrom"], int(r["pos"]), r["alt"])
        if k in klass:
            nf_pass[k] = r["pass"]
    tab = collections.defaultdict(collections.Counter)
    for k, (pat, cl) in klass.items():
        if cl in ("low_qual", "shared_no_cn"):
            continue
        n = ncell.get(k, 0)
        if n < 3:
            where = "sc_called_lt3"
        elif n > 116:
            where = "sc_called_gt116"
        elif k not in nf_pass:
            where = "gnomad_removed"
        elif nf_pass[k] != "1":
            where = "normal_removed"
        elif k in site_clade:
            where = "+".join(sorted(site_clade[k], key=lambda x: int(x[1:])))
        else:
            where = "used_not_specific"
        tab[(cl, pat)][where] += 1
    with open(os.path.join(out, "clone_to_sc.tsv"), "w") as fh:
        fh.write("class\tpattern\tn_snv\twhere\n")
        for (cl, pat), cnt in sorted(tab.items(), key=lambda x: (x[0][0], -sum(x[1].values()))):
            fh.write(f"{cl}\t{pat}\t{sum(cnt.values())}\t"
                     + "; ".join(f"{w}:{n}" for w, n in cnt.most_common()) + "\n")


if __name__ == "__main__":
    main()
