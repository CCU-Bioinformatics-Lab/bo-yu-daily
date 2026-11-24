"""Group-level scoring for 3-clone runs (README §3). No per-SNV rule.
Usage: python3 -I summarize_group.py LABEL=RUN_ROOT:MODE [...]   -> prints a summary; writes per_tree.tsv here
  e.g. a1=/bip8_disk/boyu114/clone3_group_2026-11-17/d5.3:a1
"""
import csv, statistics as st, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
TOL, CLOSE = 0.05, 0.1


def read(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def parse_newick(text):   # same as ../../haploclone_reconstruction/2026-11-15_close_ccf_oracle/group_level.py
    text = text.strip().rstrip(";")
    parent, i, kids = {}, 0, [[]]
    while i < len(text):
        ch = text[i]
        if ch == "(":
            kids.append([]); i += 1
        elif ch in ",)":
            i += 1
            if ch == ")":
                j = i
                while j < len(text) and text[j] not in ",()":
                    j += 1
                name = text[i:j]; i = j
                for k in kids.pop():
                    parent[k] = name
                kids[-1].append(name)
        else:
            j = i
            while j < len(text) and text[j] not in ",()":
                j += 1
            kids[-1].append(text[i:j]); i = j
    return parent


def match(true_ccf, rec_ccf):   # same as group_level.match: order-preserving 1-D optimal matching
    T = sorted(true_ccf, key=true_ccf.get); R = sorted(rec_ccf, key=rec_ccf.get)
    swap = len(T) > len(R)
    A, B, ca, cb = (R, T, rec_ccf, true_ccf) if swap else (T, R, true_ccf, rec_ccf)
    n, m = len(A), len(B); INF = float("inf")
    f = [[INF] * (m + 1) for _ in range(n + 1)]; f[0] = [0.0] * (m + 1)
    for i in range(1, n + 1):
        for j in range(i, m + 1):
            f[i][j] = min(f[i][j - 1], f[i - 1][j - 1] + abs(ca[A[i - 1]] - cb[B[j - 1]]))
    pairs, i, j = {}, n, m
    while i > 0:
        if j > i and f[i][j] == f[i][j - 1]:
            j -= 1
        else:
            pairs[A[i - 1]] = B[j - 1]; i -= 1; j -= 1
    return {b: a for a, b in pairs.items()} if swap else pairs


def score(tccf, tpar, rccf, rpar):   # same rule as group_level.score
    mp = match(tccf, rccf)
    found = {c for c, r in mp.items() if abs(tccf[c] - rccf[r]) <= TOL}
    count_ok = len(rccf) == len(tccf)
    tree_ok = count_ok and len(found) == len(tccf) and all(
        rpar.get(mp[c]) == ("root" if tpar[c] == "root" else mp[tpar[c]]) for c in tccf)
    return len(found), count_ok, tree_ok


def min_gap(tccf):
    v = sorted(tccf.values())
    return min(b - a for a, b in zip(v, v[1:]))


rows, labels = [], []
for arg in sys.argv[1:]:
    label, rest = arg.split("=", 1); root, mode = rest.rsplit(":", 1); labels.append(label)
    W = Path(root) / "work"
    for s in sorted({int(p.name[2:]) for p in W.glob("in*") if p.is_dir()}):
        tt = read(W / f"in{s}" / "truth_tree.tsv")
        tccf = {r["clone"]: float(r["true_ccf"]) for r in tt}; tpar = {r["clone"]: r["parent"] for r in tt}
        n_snv = {c: 0 for c in tccf}
        for r in read(W / f"in{s}" / "truth.tsv"):
            n_snv[r["clone"]] += 1
        shape = "chain" if any(tpar[c] != "root" and tpar[tpar[c]] != "root" for c in tccf) else "branch"
        for h in (1, 2):
            run = W / f"run_s{s}_{mode}_h{h}"
            if not Path(f"{run}_map.tsv").exists():
                continue
            m = read(f"{run}_map.tsv")
            rccf = {r["clone_id"]: float(r["ccf"]) for r in m}
            rpar = {c: p for c, p in parse_newick(open(f"{run}_map.nwk").read()).items() if c in rccf}
            fo, ck, tk = score(tccf, tpar, rccf, rpar)
            rows.append(dict(label=label, tree=s, seed=h, shape=shape, min_gap=round(min_gap(tccf), 3),
                             truth=" ".join(f"{tccf[c]:.2f}({n_snv[c]})" for c in sorted(tccf, key=lambda c: -tccf[c])),
                             rec=" ".join(f"{v:.2f}" for v in sorted(rccf.values(), reverse=True)),
                             found=fo, count_ok=int(ck), tree_ok=int(tk)))
with open(HERE / "per_tree.tsv", "w") as fh:
    fh.write("\t".join(rows[0]) + "\n")
    for r in rows:
        fh.write("\t".join(str(v) for v in r.values()) + "\n")
print("group level (CCF within 0.05); counts are runs (trees x 2 seeds)")
print(f"{'setting':<14}{'subset':<26}{'runs':>5}{'count right':>13}{'tree right':>12}{'found (mean)':>16}")
for label in labels:
    rr = [r for r in rows if r["label"] == label]
    for name, sel in (("all", lambda r: True), ("close (min gap < 0.1)", lambda r: r["min_gap"] < CLOSE),
                      ("other (min gap >= 0.1)", lambda r: r["min_gap"] >= CLOSE)):
        x = [r for r in rr if sel(r)]
        if x:
            print(f"{label:<14}{name:<26}{len(x):>5}{sum(r['count_ok'] for r in x):>9}/{len(x):<3}{sum(r['tree_ok'] for r in x):>8}/{len(x):<3}"
                  f"{st.mean(r['found'] for r in x):>12.2f}")
