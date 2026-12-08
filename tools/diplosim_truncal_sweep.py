#!/usr/bin/env python3
"""Sweep prop_truncal_snvs only and census the truth-tree topology (outputs deleted after reading).

Each seed draws its truncal proportion from U(LO, HI) with random.Random(seed); every other
diplosim parameter is fixed by the arguments after "--". For each run it records the topology
(3 clones: main clone with 2 children = branch, 1 child = linear; other n: child-count string),
the truncal proportion actually used, SNVs on each subclone edge, and each subclone's true CCF
(cloneprops proportion summed over its subtree).

Usage: python3 -I tools/diplosim_truncal_sweep.py DIPLOSIM_BIN FIRST LAST LO HI OUT_TSV -- <diplosim params>
"""
import collections
import csv
import random
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def one(binary, params, seed, lo, hi, tmp):
    p = random.Random(seed).uniform(lo, hi)
    d = tmp / f"s{seed}"
    r = subprocess.run([binary, *params, "--prop-truncal-snvs", f"{p:.6f}", "--seed", str(seed), "--out", str(d)],
                       capture_output=True)
    if r.returncode != 0:
        shutil.rmtree(d, ignore_errors=True)
        return {"seed": seed, "prop_truncal": p, "shape": "failed"}
    kids, snvs, root, truncal = collections.defaultdict(list), {}, None, 0
    for e in csv.DictReader(open(d / "diplosim_treeedges.tsv"), delimiter="\t"):
        if e["Truncal"] == "Yes":
            root, truncal = e["Child"], int(e["SNVs"])
        else:
            kids[e["Parent"]].append(e["Child"])
            snvs[e["Child"]] = int(e["SNVs"])
    prop = {c["Clone"]: float(c["Proportion"]) for c in csv.DictReader(open(d / "diplosim_cloneprops.tsv"), delimiter="\t")}

    def ccf(n):
        return prop.get(n, 0.0) + sum(ccf(k) for k in kids[n])

    n_root = len(kids[root])
    total_sub = len(snvs)
    if total_sub == 2:
        shape = "branch" if n_root == 2 else "linear"
    else:
        shape = f"root{n_root}"
    subs = sorted(snvs, key=lambda n: -ccf(n))
    shutil.rmtree(d)
    return {"seed": seed, "prop_truncal": p, "shape": shape, "truncal_snvs": truncal,
            "sub_snvs": ",".join(str(snvs[n]) for n in subs),
            "sub_ccf": ",".join(f"{ccf(n):.3f}" for n in subs)}


def main():
    binary, first, last, lo, hi, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), Path(sys.argv[6])
    params = sys.argv[sys.argv.index("--") + 1:]
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(dir=out.parent))
    with ThreadPoolExecutor(16) as ex:
        rows = list(ex.map(lambda s: one(binary, params, s, lo, hi, tmp), range(first, last + 1)))
    shutil.rmtree(tmp)
    cols = ["seed", "prop_truncal", "shape", "truncal_snvs", "sub_snvs", "sub_ccf"]
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4f}" if c == "prop_truncal" else str(r.get(c, "")) for c in cols) + "\n")
    print(collections.Counter(r["shape"] for r in rows))


if __name__ == "__main__":
    main()
