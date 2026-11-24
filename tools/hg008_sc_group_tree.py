#!/usr/bin/env python3
"""Arrange the plan-A site groups (hg008_sc_site_groups.py, cells only) into a tree.

Rules fixed in lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/README.md section 11:
  1. merge groups whose carrier sets have Jaccard >= 0.8 (union of carriers, sites summed), largest first
  2. two branches (smaller size s): overlap >= 0.9 s nested, <= 0.1 s disjoint, else conflict
  3. by site count, accept a branch only if it conflicts with no accepted branch
  4. parent = smallest accepted branch that contains it; else the root (all cells)
  6. top-chromosome share of each branch's sites (>= 0.8 flagged; annotation only)

Second version (README section 14, add SITE_MATRIX.npz): skip branches with >= 80% of sites on their top two
chromosomes (copy-number markers); nested >= 0.8 s, disjoint <= 0.2 s; merged carriers recomputed as cells calling
>= 50% of the merged sites; branches with >= 115 carriers count as the root.

Usage:
  python3 tools/hg008_sc_group_tree.py GROUPS_REAL.tsv OUT_DIR [SITE_MATRIX.npz]
Outputs (OUT_DIR): branches.tsv (id, n_sites, n_cells, parent, status, top_chrom, top_share, carriers, merged)
"""
import collections
import csv
import os
import sys

MERGE, NEST, DISJ, FLAG = 0.8, 0.9, 0.1, 0.8
V2 = {"nest": 0.8, "disj": 0.2, "top2": 0.8, "root": 115, "carry": 0.5}


def main():
    path, out = sys.argv[1:3]
    v2 = len(sys.argv) > 3
    global NEST, DISJ
    if v2:
        import numpy as np
        d = np.load(sys.argv[3])
        mat, cell_names = d["m"], d["cells"]
        col = {s: j for j, s in enumerate(d["sites"])}
        NEST, DISJ = V2["nest"], V2["disj"]
    os.makedirs(out, exist_ok=True)
    gs = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gs.append({"ids": [r["group"]], "cells": set(r["carriers"].split(",")),
                       "sites": r["sites"].split(",")})
    gs.sort(key=lambda g: -len(g["sites"]))

    merged = []
    for g in gs:
        for b in merged:
            if len(g["cells"] & b["cells"]) / len(g["cells"] | b["cells"]) >= MERGE:
                b["cells"] |= g["cells"]
                b["sites"] += g["sites"]
                b["ids"] += g["ids"]
                break
        else:
            merged.append({k: (v.copy() if hasattr(v, "copy") else v) for k, v in g.items()})
    merged.sort(key=lambda b: -len(b["sites"]))
    for b in merged:
        chroms = collections.Counter(x.split(":")[0] for x in b["sites"])
        b["top2"] = sum(n for _, n in chroms.most_common(2)) / len(b["sites"])
        b["skip"] = ""
        if v2:
            if len(b["ids"]) > 1:
                frac = mat[:, [col[x] for x in b["sites"]]].mean(1)
                b["cells"] = set(cell_names[frac >= V2["carry"]])
            if b["top2"] >= V2["top2"]:
                b["skip"] = "cn_marker"
            elif len(b["cells"]) >= V2["root"]:
                b["skip"] = "root"

    def relation(a, b):
        s = min(len(a), len(b))
        o = len(a & b)
        return "nested" if o >= NEST * s else "disjoint" if o <= DISJ * s else "conflict"

    accepted = []
    for b in merged:
        if b["skip"]:
            b["status"] = b["skip"]
            continue
        clash = [a for a in accepted if relation(a["cells"], b["cells"]) == "conflict"]
        b["status"] = "tree" if not clash else "conflict:" + "+".join(a["ids"][0] for a in clash[:3])
        if not clash:
            accepted.append(b)
    for b in accepted:
        par = [a for a in accepted if a is not b and len(a["cells"]) > len(b["cells"])
               and relation(a["cells"], b["cells"]) == "nested"]
        b["parent"] = min(par, key=lambda a: len(a["cells"]))["ids"][0] if par else "root"

    with open(os.path.join(out, "branches.tsv"), "w") as fh:
        fh.write("id\tn_sites\tn_cells\tparent\tstatus\ttop_chrom\ttop_share\tflag_one_chrom\ttop2_share\tcarriers\tmerged\n")
        for b in merged:
            chroms = collections.Counter(s.split(":")[0] for s in b["sites"])
            top, n = chroms.most_common(1)[0]
            share = n / len(b["sites"])
            fh.write(f"{b['ids'][0]}\t{len(b['sites'])}\t{len(b['cells'])}\t{b.get('parent', '')}\t{b['status']}\t"
                     f"{top}\t{share:.2f}\t{int(share >= FLAG)}\t{b['top2']:.2f}\t{','.join(sorted(b['cells']))}\t{','.join(b['ids'])}\n")
    st = collections.Counter(b["status"].split(":")[0] for b in merged)
    print(f"groups {len(gs)} -> branches {len(merged)}; status {dict(st)}")


if __name__ == "__main__":
    main()
