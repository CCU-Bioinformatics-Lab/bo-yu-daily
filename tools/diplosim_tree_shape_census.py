#!/usr/bin/env python3
"""Re-run diplosim for a seed range and classify each truth tree's shape (outputs deleted after reading).

Shape rule = lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/plot_trees.py shape(): main clone with 3 children = star;
1 child whose child has 1 child = linear; 1 child with 2 children = fork_below; else fork_root.
Usage: python3 tools/diplosim_tree_shape_census.py DIPLOSIM_BIN FIRST LAST OUT_TSV -- <diplosim params>
"""
import collections
import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

binary, first, last, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4])
params = sys.argv[sys.argv.index("--") + 1:]
tmp = Path(tempfile.mkdtemp(dir=out.parent))
rows = []
for seed in range(first, last + 1):
    d = tmp / f"s{seed}"
    r = subprocess.run([binary, *params, "--seed", str(seed), "--out", str(d)], capture_output=True)
    if r.returncode != 0:
        rows.append((seed, "failed"))
        continue
    kids, root = collections.defaultdict(list), None
    for e in csv.DictReader(open(d / "diplosim_treeedges.tsv"), delimiter="\t"):
        if e["Truncal"] == "Yes":
            root = e["Child"]
        else:
            kids[e["Parent"]].append(e["Child"])
    n1 = len(kids[root])
    if n1 == 3:
        sh = "star"
    elif n1 == 1:
        sh = "linear" if len(kids[kids[root][0]]) == 1 else "fork_below"
    else:
        sh = "fork_root"
    rows.append((seed, sh))
    shutil.rmtree(d)
shutil.rmtree(tmp)
with open(out, "w") as fh:
    fh.write("seed\tshape\n")
    for s, sh in rows:
        fh.write(f"{s}\t{sh}\n")
print(collections.Counter(sh for _, sh in rows))
