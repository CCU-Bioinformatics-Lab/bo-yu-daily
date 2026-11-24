#!/usr/bin/env python3
"""Plan A small check: find groups of sites that sit in the same set of single cells (HG008, cells only).

Rules are fixed in lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree/README.md section 7:
sites called in 10..110 cells; site similarity = Jaccard of cell sets; >= 0.6 = same cell set; greedy
grouping (seed = site with most neighbours, group = seed + its neighbours, remove, repeat); keep groups of
>= 5 sites; carrier cells = cells calling >= 50% of the group's sites.
Runs on the real matrix and on N_SHUFFLE shuffles (each site keeps its cell count, cells drawn at random).

Usage:
  python3 tools/hg008_sc_site_groups.py SITE_MATRIX.npz OUT_DIR [N_SHUFFLE] [chance]
  (add 'chance' for the second version, README section 9)
Outputs (OUT_DIR): groups_real.tsv, groups_shuffle<k>.tsv (group, n_sites, n_carriers, carriers)
"""
import os
import sys

import numpy as np
from scipy.stats import hypergeom

LO, HI, SIM, MIN_SITES, CARRY = 10, 110, 0.6, 5, 0.5


def min_overlap(n_cells, alpha):
    """kmin[a, b]: smallest overlap k with P(overlap >= k | random, a and b of n_cells) <= alpha."""
    kmin = np.full((n_cells + 1, n_cells + 1), n_cells + 1, dtype=np.int32)
    for a in range(LO, HI + 1):
        for b in range(a, HI + 1):
            ks = np.arange(0, min(a, b) + 1)
            ok = np.flatnonzero(hypergeom.sf(ks - 1, n_cells, a, b) <= alpha)
            if len(ok):
                kmin[a, b] = kmin[b, a] = ks[ok[0]]
    return kmin


def groups(x, chance=False):
    """x: cells x sites bool. Return list of (site indices, carrier mask).
    chance=True (second version, README section 9): also require overlap above random (Bonferroni)."""
    f = x.astype(np.float32)
    inter = f.T @ f
    n = f.sum(0)
    jac = inter / (n[:, None] + n[None, :] - inter)
    nb = jac >= SIM
    del jac
    if chance:
        m = x.shape[1]
        kmin = min_overlap(x.shape[0], 0.05 / (m * (m - 1) / 2))
        ni = n.astype(np.int32)
        for i in range(0, m, 2000):
            nb[i:i + 2000] &= inter[i:i + 2000] >= kmin[ni[i:i + 2000, None], ni[None, :]]
    del inter
    np.fill_diagonal(nb, False)
    alive = np.ones(x.shape[1], dtype=bool)
    out = []
    while True:
        deg = (nb & alive[None, :]).sum(1) * alive
        seed = int(deg.argmax())
        if deg[seed] + 1 < MIN_SITES:
            break
        members = np.flatnonzero(nb[seed] & alive)
        members = np.append(members, seed)
        alive[members] = False
        carriers = x[:, members].mean(1) >= CARRY
        out.append((members, carriers))
    return out


def write(path, gs, cells, sites=None):
    with open(path, "w") as fh:
        fh.write("group\tn_sites\tn_carriers\tcarriers" + ("\tsites" if sites is not None else "") + "\n")
        for i, (m, c) in enumerate(gs, 1):
            extra = ("\t" + ",".join(sites[m])) if sites is not None else ""
            fh.write(f"G{i}\t{len(m)}\t{int(c.sum())}\t{','.join(cells[c])}{extra}\n")


def main():
    npz, out = sys.argv[1:3]
    n_shuf = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    chance = len(sys.argv) > 4 and sys.argv[4] == "chance"
    os.makedirs(out, exist_ok=True)
    d = np.load(npz)
    m, cells = d["m"], d["cells"]
    k = m.sum(0)
    keep = (k >= LO) & (k <= HI)
    x = m[:, keep]
    site_names = d["sites"][keep]
    print(f"sites {LO}-{HI} cells: {x.shape[1]}")
    g = groups(x, chance)
    write(os.path.join(out, "groups_real.tsv"), g, cells, site_names)
    print(f"real: {len(g)} groups; sizes {[len(a) for a, _ in g[:15]]}")
    for s in range(1, n_shuf + 1):
        rng = np.random.default_rng(s)
        y = np.zeros_like(x)
        for j, c in enumerate(x.sum(0)):
            y[rng.choice(x.shape[0], c, replace=False), j] = True
        gs = groups(y, chance)
        write(os.path.join(out, f"groups_shuffle{s}.tsv"), gs, cells)
        print(f"shuffle {s}: {len(gs)} groups; sizes {[len(a) for a, _ in gs[:15]]}")


if __name__ == "__main__":
    main()
