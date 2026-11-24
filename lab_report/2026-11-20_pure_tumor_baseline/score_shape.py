#!/usr/bin/env python3
"""Score the 2026-11-20 pure-tumour baseline: clone count and tree shape (rules in README §3).

For each run (tree x mode x haploclone seed) under WORK_DIR:
  count_ok  inferred clone count (outlier clone excluded) == true clone count
  shape_ok  rooted, unlabelled tree shape of the inferred tree == that of the truth tree
  full_ok   count_ok and shape_ok
SNV assignment is not used. The truth root ("root") is the normal cell; haploclone's "root" is its
dummy root. Both sit above the tumour clones, so both shapes are compared with the root included.

Usage: python3 score_shape.py WORK_DIR OUT_DIR
Writes OUT_DIR/per_run.tsv and OUT_DIR/summary.tsv; prints the summary.
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from eval_diplosim_haploclone import newick_parents  # noqa: E402

tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))


def shape(parent, root="root"):
    """Canonical string of a rooted, unlabelled tree (AHU encoding)."""
    kids = defaultdict(list)
    for c, p in parent.items():
        kids[p].append(c)

    def enc(n):
        return "(" + "".join(sorted(enc(k) for k in kids[n])) + ")"

    return enc(root)


def shape_name(code):
    names = {"(())": "1 群", "((()))": "2 群直線", "(()())": "2 群並列",
             "(((())))": "直線", "((()()))": "分支"}
    return names.get(code, f"{code.count('(') - 1} 群其他")


def main():
    work, out = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for nwk in sorted(work.glob("run_s*_map.nwk")):
        s, mode, h = re.match(r"run_s(\d+)_(\w+?)_h(\d+)_map\.nwk", nwk.name).groups()
        truth = tsv(work / f"in{s}" / "truth_tree.tsv")
        t_parent = {r["clone"]: r["parent"] for r in truth}
        i_parent = newick_parents(nwk.read_text())
        i_parent = {c: p for c, p in i_parent.items() if c != "root"}
        table = tsv(str(nwk).replace(".nwk", ".tsv"))
        clones = {r["clone_id"] for r in table if r["clone_id"] not in ("-1", "outlier")}
        # nodes in the newick with no SNV would still be clones of the tree; count newick nodes
        tree_nodes = set(i_parent)
        assert clones <= tree_nodes, (nwk, clones, tree_nodes)
        n_inf, n_true = len(tree_nodes), len(t_parent)
        ts, is_ = shape(t_parent), shape(i_parent)
        true_ccf = sorted((float(r["true_ccf"]) for r in truth), reverse=True)
        inf_ccf = sorted({float(r["ccf"]) for r in table if r["clone_id"] in tree_nodes}, reverse=True)
        n_out = sum(r["clone_id"] not in tree_nodes for r in table)
        rows.append({
            "sim_seed": int(s), "mode": mode, "hc_seed": int(h),
            "true_shape": shape_name(ts), "inf_shape": shape_name(is_),
            "true_clones": n_true, "inf_clones": n_inf,
            "count_ok": int(n_inf == n_true), "shape_ok": int(ts == is_),
            "full_ok": int(n_inf == n_true and ts == is_),
            "true_ccf": ",".join(f"{x:.2f}" for x in true_ccf),
            "inf_ccf": ",".join(f"{x:.2f}" for x in inf_ccf),
            "outlier_snvs": n_out,
        })
    rows.sort(key=lambda r: (r["sim_seed"], r["mode"], r["hc_seed"]))
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "per_run.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    summ = []
    for mode in sorted({r["mode"] for r in rows}):
        for tshape in ("全部", "直線", "分支"):
            sub = [r for r in rows if r["mode"] == mode and (tshape == "全部" or r["true_shape"] == tshape)]
            if not sub:
                continue
            summ.append({
                "mode": mode, "true_shape": tshape, "runs": len(sub),
                "trees": len({r["sim_seed"] for r in sub}),
                "count_ok": sum(r["count_ok"] for r in sub),
                "shape_ok": sum(r["shape_ok"] for r in sub),
                "full_ok": sum(r["full_ok"] for r in sub),
                "mean_inf_clones": f"{sum(r['inf_clones'] for r in sub) / len(sub):.2f}",
            })
    with open(out / "summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, summ[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(summ)
    for r in summ:
        print("\t".join(str(v) for v in r.values()))


if __name__ == "__main__":
    main()
