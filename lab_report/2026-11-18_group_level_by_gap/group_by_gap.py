"""Clone-level scoring broken down by CCF gap (README §3). Re-scores existing runs; no re-simulation.

python3 group_by_gap.py > summary.txt   (writes per_clone.tsv, per_pair.tsv next to this script)
Functions parse_newick/match/score/em/best_em are copied verbatim from
../2026-11-15_close_ccf_oracle/group_level.py into _shared.py.
"""
import csv
import math
import statistics as st
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL, ERR, N_RAND = 0.05, 1e-3, 20
exec(open(HERE / "_shared.py").read())
JOBS = [("30x", Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c02_depth30/work"), range(1, 11)),
        ("60x", Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c01_center/work"), range(1, 11)),
        ("60x", Path("/bip8_disk/boyu114/diplosim_hp_ccf_2026-11-16/hc60/work"), range(101, 161)),
        ("120x", Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c03_depth120/work"), range(1, 11)),
        ("400x", Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c04_depth400/work"), range(1, 11))]
BINS = [(0, 0.05, "<0.05"), (0.05, 0.1, "0.05-0.1"), (0.1, 0.2, "0.1-0.2"), (0.2, 9, ">=0.2")]


def read(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def found_set(tccf, rccf):
    mp = match(tccf, rccf)
    return {c for c, r in mp.items() if abs(tccf[c] - rccf[r]) <= TOL}


def one_tree(arg):
    depth, W, s = arg
    rng_local = np.random.default_rng(s * 7919 + len(depth))
    global rng
    rng = rng_local
    tt = read(W / f"in{s}/truth_tree.tsv")
    tccf = {r["clone"]: float(r["true_ccf"]) for r in tt}
    trunk = {r["clone"] for r in tt if r["parent"] == "root"}
    gap = {c: min(abs(tccf[c] - tccf[o]) for o in tccf if o != c) for c in tccf}
    res = {}   # (method, mode) -> list of found-sets (one per seed / one for ceilings)
    for mode, fname in (("base", "data.tsv"), ("a1", "data_hp.tsv")):
        res[("hc", mode)] = [found_set(tccf, {r["clone_id"]: float(r["ccf"])
                                              for r in read(W / f"run_s{s}_{mode}_h{h}_map.tsv")}) for h in (1, 2)]
        ks, ns, sc = [], [], []
        for r in read(W / f"in{s}/{fname}"):
            t = float(r["tumour_content"])
            if mode == "base":
                ks.append(int(r["alt_counts"])); ns.append(int(r["ref_counts"]) + int(r["alt_counts"])); sc.append(t / 2)
            else:
                h = "1" if r["snv_hp"] == "HP1" else "2"
                ks.append(int(r[f"alt_hp{h}"])); ns.append(int(r[f"ref_hp{h}"]) + int(r[f"alt_hp{h}"])); sc.append(t)
        k, n, scale = np.array(ks, float), np.array(ns, float), np.array(sc)
        K = len(tccf)
        _, fA = best_em(k, n, scale, K, extra=np.array(sorted(tccf.values())))
        res[("ceilA", mode)] = [found_set(tccf, {str(i): v for i, v in enumerate(fA)})]
        best = None
        for Kc in range(1, K + 4):
            ll, fB = best_em(k, n, scale, Kc)
            bic = -2 * ll + (2 * Kc - 1) * math.log(len(k))
            if best is None or bic < best[0]:
                best = (bic, fB)
        res[("ceilB", mode)] = [found_set(tccf, {str(i): v for i, v in enumerate(best[1])})]
    clones = []
    for c in tccf:
        if c in trunk:
            continue
        row = {"depth": depth, "tree": s, "clone": c, "ccf": tccf[c], "gap": gap[c]}
        for (meth, mode), fs in res.items():
            row[f"{meth}_{mode}"] = st.mean(c in f for f in fs)
        clones.append(row)
    pairs = []
    cl = sorted(tccf)
    for i, a in enumerate(cl):
        for b in cl[i + 1:]:
            d = abs(tccf[a] - tccf[b])
            if d >= 0.1:
                continue
            row = {"depth": depth, "tree": s, "a": a, "b": b, "diff": d, "with_trunk": int(a in trunk or b in trunk)}
            for (meth, mode), fs in res.items():
                row[f"{meth}_{mode}"] = st.mean((a in f and b in f) for f in fs)
            pairs.append(row)
    return clones, pairs


def write(path, rows):
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    args = [(d, W, s) for d, W, seeds in JOBS for s in seeds]
    with Pool(16) as p:
        out = p.map(one_tree, args)
    clones = [r for c, _ in out for r in c]
    pairs = [r for _, pr in out for r in pr]
    write(HERE / "per_clone.tsv", clones); write(HERE / "per_pair.tsv", pairs)
    cols = [f"{m}_{md}" for m in ("hc", "ceilA", "ceilB") for md in ("base", "a1")]
    print("指標一：非主幹群找回比例（%）。欄位 haploclone base/a1 | 天花板甲 base/a1 | 天花板乙 base/a1")
    for depth in ("30x", "60x", "120x", "400x"):
        for lo, hi, lab in BINS:
            g = [r for r in clones if r["depth"] == depth and lo <= r["gap"] < hi]
            if not g:
                continue
            v = [100 * st.mean(r[c] for r in g) for c in cols]
            print(f"{depth:>5} gap {lab:<9} n={len(g):>3} | hc {v[0]:5.1f}/{v[1]:5.1f} | A {v[2]:5.1f}/{v[3]:5.1f} | B {v[4]:5.1f}/{v[5]:5.1f}")
    print("\n指標二：CCF 差 < 0.1 的相近對，兩群都找回（分開）的比例（%）")
    for depth in ("30x", "60x", "120x", "400x"):
        for wt, lab in ((0, "非主幹對"), (1, "含主幹對")):
            for lo, hi, dl in ((0, 0.05, "<0.05"), (0.05, 0.1, "0.05-0.1")):
                g = [r for r in pairs if r["depth"] == depth and r["with_trunk"] == wt and lo <= r["diff"] < hi]
                if not g:
                    continue
                v = [100 * st.mean(r[c] for r in g) for c in cols]
                print(f"{depth:>5} {lab} diff {dl:<9} n={len(g):>3} | hc {v[0]:5.1f}/{v[1]:5.1f} | A {v[2]:5.1f}/{v[3]:5.1f} | B {v[4]:5.1f}/{v[5]:5.1f}")
