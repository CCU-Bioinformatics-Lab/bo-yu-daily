#!/usr/bin/env python3
"""Build a cell tree from the 119 HG008 PTA single cells alone (no clone data).

Input sites: single-cell candidates (hg008_sc_candidate_matrix.py) that pass the normal-BAM
germline filter (hg008_sc_normal_filter.py). Steps:
  1. Binary cell x site matrix: 1 = the cell's PASS VCF calls the site's ALT.
  2. Keep sites called in MIN_CELLS..MAX_CELLS cells (subclonal candidates).
  3. Cell distance = Jaccard distance over those sites; UPGMA (average linkage) tree.
  4. Bootstrap: resample sites with replacement N_BOOT times; clade support = fraction of
     bootstrap trees that contain the exact same cell set.
  5. For each supported clade (support >= 0.9, >= 3 cells and not all cells), its specific
     sites: called in >= 50% of clade cells and >= 90% of the site's calls are inside the clade.

Usage:
  python3 tools/hg008_sc_tree_build.py NORMAL_FILTER.tsv CAND_CALLS.tsv.gz OUT_DIR [N_BOOT]
Outputs (OUT_DIR):
  site_matrix.npz   cells, site keys and the binary matrix (after the normal filter)
  tree.nwk          UPGMA tree (cell names)
  clades.tsv        clade id, n_cells, support, n_specific_sites, cells
  clade_sites.tsv   clade id, chrom, pos, ref, alt, n_cells_called, n_in_clade
"""
import csv
import gzip
import os
import sys

import numpy as np
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import pdist

MIN_CELLS, MAX_CELLS = 3, 116
SUPPORT, MIN_CLADE = 0.9, 3
SITE_IN_CLADE, SITE_COVER = 0.9, 0.5


def load(nf_path, calls_path):
    sites = []
    with open(nf_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["pass"] == "1":
                sites.append((r["chrom"], int(r["pos"]), r["ref"], r["alt"]))
    idx = {(s[0], s[1]): i for i, s in enumerate(sites)}
    cells, rows, cols = {}, [], []
    with gzip.open(calls_path, "rt") as fh:
        next(fh)
        for line in fh:
            cell, c, p = line.split("\t")[:3]
            j = idx.get((c, int(p)))
            if j is None:
                continue
            rows.append(cells.setdefault(cell, len(cells)))
            cols.append(j)
    m = np.zeros((len(cells), len(sites)), dtype=bool)
    m[rows, cols] = True
    names = sorted(cells, key=cells.get)
    return names, sites, m


def clades_of(m):
    """Return the set of cell-index frozensets for all internal nodes of the UPGMA tree."""
    z = linkage(pdist(m, "jaccard"), "average")
    root = to_tree(z)
    out, stack = {}, [root]
    while stack:
        n = stack.pop()
        if not n.is_leaf():
            out[frozenset(n.pre_order())] = n
            stack += [n.get_left(), n.get_right()]
    return root, out


def newick(node, names):
    if node.is_leaf():
        return names[node.id]
    return f"({newick(node.get_left(), names)},{newick(node.get_right(), names)})"


def main():
    nf, calls, out = sys.argv[1:4]
    n_boot = int(sys.argv[4]) if len(sys.argv) > 4 else 200
    os.makedirs(out, exist_ok=True)
    names, sites, m = load(nf, calls)
    np.savez_compressed(os.path.join(out, "site_matrix.npz"), cells=np.array(names),
                        sites=np.array([f"{c}:{p}:{r}:{a}" for c, p, r, a in sites]), m=m)
    n = m.sum(0)
    keep = (n >= MIN_CELLS) & (n <= MAX_CELLS)
    x = m[:, keep]
    print(f"cells {len(names)}; sites after normal filter {len(sites)}; used for tree {x.shape[1]}")
    root, clades = clades_of(x)
    with open(os.path.join(out, "tree.nwk"), "w") as fh:
        fh.write(newick(root, names) + ";\n")

    rng = np.random.default_rng(1)
    hits = dict.fromkeys(clades, 0)
    for _ in range(n_boot):
        _, bc = clades_of(x[:, rng.integers(0, x.shape[1], x.shape[1])])
        for c in hits:
            hits[c] += c in bc

    kept_sites = [s for s, k in zip(sites, keep) if k]
    ncell = x.sum(0)
    rows = []
    for c, h in hits.items():
        sup = h / n_boot
        if sup < SUPPORT or len(c) < MIN_CLADE or len(c) == len(names):
            continue
        members = np.zeros(len(names), dtype=bool)
        members[list(c)] = True
        inside = x[members].sum(0)
        spec = (inside >= SITE_COVER * members.sum()) & (inside >= SITE_IN_CLADE * ncell)
        rows.append((len(c), sup, members, spec, inside))
    rows.sort(key=lambda r: -r[0])
    with open(os.path.join(out, "clades.tsv"), "w") as fc, \
            open(os.path.join(out, "clade_sites.tsv"), "w") as fs:
        fc.write("clade\tn_cells\tsupport\tn_specific_sites\tcells\n")
        fs.write("clade\tchrom\tpos\tref\talt\tn_cells_called\tn_in_clade\n")
        for i, (k, sup, mem, spec, inside) in enumerate(rows, 1):
            cid = f"K{i}"
            cells = ",".join(np.array(names)[mem])
            fc.write(f"{cid}\t{k}\t{sup:.3f}\t{int(spec.sum())}\t{cells}\n")
            for j in np.flatnonzero(spec):
                c, p, r, a = kept_sites[j]
                fs.write(f"{cid}\t{c}\t{p}\t{r}\t{a}\t{ncell[j]}\t{inside[j]}\n")
    print(f"clades with support >= {SUPPORT}: {len(rows)}")


if __name__ == "__main__":
    main()
