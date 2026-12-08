#!/usr/bin/env python3
"""Morita 2020 AML single-cell trees: tree-shape class vs bulk truncal fraction (same layout as
tools/truncal_vs_treeshape.py, which made deck page 9 for TCGA / TRACERx).

Re-analysis. Rules fixed before looking at results (2026-11-30):
  Tree: author SCITE mutation tree (gene level, via TreeMHN). Every mutation node = one clone
    (cells carrying that mutation set). Root = normal cells.
  Keep trees whose root has exactly one child (one founder clone); others counted as "polyclonal"
    and excluded. N = number of mutation nodes (incl. founder). Keep N >= 3.
  Tree score / r / class exactly as tools/truncal_vs_treeshape.py (linear r < 0.25, mixed, star r > 0.75).
    N = 3: linear = A->B->C, branched = A->{B,C}.
  truncal = bulk truncal from Supplementary Data 1 (independent of the sc tree): among the tree's genes
    with a bulk VAF, fraction with VAF >= 0.5 * max VAF. Require every tree gene to have a bulk VAF.
  A. class counts by truncal tertile (N = 3 and N >= 3); B. stratified test (strata N = 3, 4, 5+),
     linear vs non-linear, 2,000 permutations, seed 1 (same function as the TCGA / TRACERx script).

Usage: python3 -I tools/morita_truncal_vs_treeshape.py <morita_trees.tsv> <SupplementaryData1.xlsx> <out_dir>
  (morita_trees.tsv from: Rscript tools/sc_panel_export.R morita <AML_tree_obj.RData> <dir>)
"""
import csv
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ts = load("ts", "truncal_vs_treeshape.py")
sc = load("sc", "sc_truncal_vs_clones.py")
BINS = [(3, 3, "3"), (4, 4, "4"), (5, 10**9, "5+")]


def main():
    trees, xlsx, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    nodes = defaultdict(dict)
    for r in csv.DictReader(open(trees), delimiter="\t"):
        nodes[r["label"]][int(r["Node_ID"])] = (r["gene"], int(r["Parent_ID"]))
    tab = sc.read_xlsx(xlsx)
    hdr = [h.split("\n")[0].strip() for h in tab[0]]
    iS, iG, iB = hdr.index("sample ID"), hdr.index("gene"), hdr.index("bulk VAF")
    bulk = defaultdict(dict)
    for row in tab[1:]:
        if len(row) <= iB or not row[iS]:
            continue
        v = ts.fnum(row[iB])
        if v is None:
            continue
        s, g = row[iS].strip(), row[iG].strip()
        bulk[s][g] = max(v, bulk[s].get(g, -1))
    log = Counter()
    rows = []
    for lab, nd in nodes.items():
        root = [i for i, (g, p) in nd.items() if g == "root"][0]
        edges = [(p, i) for i, (g, p) in nd.items() if i != root]
        founders = [c for p, c in edges if p == root]
        n_mut = len(edges)
        if n_mut < 3:
            log["N<3"] += 1
            continue
        if len(founders) != 1:
            log["polyclonal (root has >1 child)"] += 1
            continue
        n, tscore = ts.tree_score_edges([e for e in edges if e[0] != root])
        genes = [nd[i][0] for i in nd if i != root]
        bv = bulk.get(lab.split("_", 1)[1], {})
        if not all(g in bv for g in genes):
            log["missing bulk VAF"] += 1
            continue
        mx = max(bv[g] for g in genes)
        if mx <= 0:
            log["missing bulk VAF"] += 1
            continue
        tr = sum(bv[g] >= 0.5 * mx for g in genes) / len(genes)
        rr = tscore / ts.star_max(n)
        rows.append({"id": lab, "type": "AML", "n": n, "nbin": ts.nbin(n, BINS), "ts": tscore, "r": rr,
                     "cls": ts.shape_class(rr), "truncal": tr})
        log["kept"] += 1
    ts.write(out / "per_patient.tsv", ["id", "N", "tree_score", "r", "class", "bulk_truncal"],
             [[r["id"], r["n"], r["ts"], r["r"], r["cls"], r["truncal"]] for r in rows])
    ts.write(out / "filter_log.tsv", ["step", "n_trees"], sorted(log.items()))
    A, B, T = [], [], []
    ts.analyse("Morita2020", rows, ["AML"], BINS, A, B, T)
    ts.write(out / "class_by_truncal_tertile.tsv",
             ["dataset", "type", "N_set", "truncal_tertile", "truncal_range", "n", "linear", "mixed", "star",
              "frac_linear"], A)
    ts.write(out / "truncal_by_class_stratum.tsv",
             ["dataset", "type", "N_stratum", "n", "n_linear", "med_linear", "n_mixed", "med_mixed", "n_star",
              "med_star"], B)
    ts.write(out / "stratified_tests.tsv",
             ["dataset", "type", "n", "n_used_nonlinear", "diff_nonlinear_minus_linear", "p_nonlinear",
              "n_used_star", "diff_star_minus_nonstar", "p_star"], T)


if __name__ == "__main__":
    main()
