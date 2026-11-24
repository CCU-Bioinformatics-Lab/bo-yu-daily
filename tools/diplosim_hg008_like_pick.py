#!/usr/bin/env python3
"""Pick the diplosim truth tree closest to the HG008 reference tree (2026-11-24, deck tree_recon_basics page 20).

Rule fixed before looking at the results: keep linear trees only (every clone has at most one child); among them,
pick the one whose subclone CCFs (top-down) have the smallest sum of |CCF - HG008| with HG008 = 0.93, 0.40, 0.13
(share of the 119 single cells carrying each layer). HP per edge: allele A = HP1, B = HP2 (truth/snv_edges.tsv).
Usage: python3 tools/diplosim_hg008_like_pick.py RUNS_DIR OUT_DIR
"""
import collections
import csv
import sys
from pathlib import Path

RUNS, OUT = Path(sys.argv[1]), Path(sys.argv[2])
HG008 = [0.93, 0.40, 0.13]
rows = []
for d in sorted(RUNS.glob("seed*"), key=lambda p: int(p.name[4:])):
    edges = list(csv.DictReader(open(d / "diplosim_treeedges.tsv"), delimiter="\t"))
    props = {r["Clone"]: float(r["Proportion"]) for r in csv.DictReader(open(d / "diplosim_cloneprops.tsv"), delimiter="\t")}
    kids = collections.defaultdict(list)
    for e in edges:
        kids[e["Parent"]].append(e["Child"])
    snvs = {(e["Parent"], e["Child"]): int(e["SNVs"]) for e in edges}
    hp = collections.Counter()
    for r in csv.DictReader(open(d / "truth" / "snv_edges.tsv"), delimiter="\t"):
        hp[(r["PARENT"], r["CHILD"], r["ALLELE"])] += 1

    def ccf(n):
        return props.get(n, 0.0) + sum(ccf(c) for c in kids[n])

    root = next(e["Parent"] for e in edges if e["Truncal"] == "Yes")
    linear = all(len(v) <= 1 for v in kids.values())
    chain, node = [], root
    while kids[node]:
        child = kids[node][0]
        chain.append((node, child))
        node = child
    ccfs = [round(ccf(c), 3) for _, c in chain]
    dist = sum(abs(a - b) for a, b in zip(ccfs[1:], HG008)) if linear and len(ccfs) == 4 else None
    rows.append({"seed": d.name[4:], "linear": linear, "ccfs": ccfs, "dist": dist,
                 "edges": [(p, c, snvs[(p, c)], hp[(p, c, "A")], hp[(p, c, "B")]) for p, c in chain] if linear else []})
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "seeds.tsv", "w") as fh:
    fh.write("seed\tlinear\tccfs_topdown\tdist_to_hg008\n")
    for r in rows:
        fh.write(f"{r['seed']}\t{r['linear']}\t{','.join(map(str, r['ccfs']))}\t{'' if r['dist'] is None else round(r['dist'], 3)}\n")
best = min((r for r in rows if r["dist"] is not None), key=lambda r: r["dist"])
with open(OUT / "picked.tsv", "w") as fh:
    fh.write("seed\tlayer\tccf\tsnvs\thp1\thp2\n")
    for k, ((p, c, n, a, b), f) in enumerate(zip(best["edges"], best["ccfs"])):
        fh.write(f"{best['seed']}\tclone {k + 1}\t{f}\t{n}\t{a}\t{b}\n")
print(f"linear: {sum(r['linear'] for r in rows)}/{len(rows)}; picked seed {best['seed']} dist {best['dist']:.3f}")
print(open(OUT / "picked.tsv").read())
