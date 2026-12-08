#!/usr/bin/env python3
"""Single-cell panel cohorts: truncal mutation fraction vs number of clones.

Re-analysis of Miles 2020 (Tapestri clone tables) and Morita 2020 (SCITE trees via TreeMHN,
plus bulk VAF from Supplementary Data 1). Rules were fixed before looking at results; they are
written in lab_report/sim_vs_real/2026-11-28_{miles2020,morita2020}_sc_truncal_vs_clones/README.md.

Inputs are TSV exports made by tools/sc_panel_export.R. Statistics reuse
tools/tracerx_truncal_vs_subclones.py (ranks, permutation Spearman, partial Spearman).

Usage:
  python3 -I tools/sc_truncal_vs_clones.py miles  <miles_clones.tsv> <pheno_updated.csv> <out_dir>
  python3 -I tools/sc_truncal_vs_clones.py morita <morita_trees.tsv> <SupplementaryData1.xlsx> <out_dir>
"""
import csv
import importlib.util
import random
import re
import statistics
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "tx", Path(__file__).resolve().parent / "tracerx_truncal_vs_subclones.py")
tx = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tx)
spearman, partial_spearman, q = tx.spearman, tx.partial_spearman, tx.q


def binlab(x, bins):
    for lo, hi, lab in bins:
        if lo <= x <= hi:
            return lab
    return None


def bin_table(rows, kkey, ykey, bins):
    out = []
    for lo, hi, lab in bins:
        ys = [r[ykey] for r in rows if lo <= r[kkey] <= hi]
        if ys:
            out.append({"bin": lab, "n": len(ys), "median": statistics.median(ys),
                        "p10": q(ys, 0.1), "p90": q(ys, 0.9)})
        else:
            out.append({"bin": lab, "n": 0, "median": "", "p10": "", "p90": ""})
    return out


def write_tsv(path, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{r[c]:.4f}" if isinstance(r[c], float) else r[c] for c in cols])


def rho_row(label, a, b, covs=None):
    if covs:
        rho, p = partial_spearman(a, b, covs)
    else:
        rho, p = spearman(a, b)
    return {"test": label, "n": len(a), "rho": rho, "perm_p": p}


# ---------------- Miles 2020 ----------------
MILES_BINS = [(1, 1, "1"), (2, 2, "2"), (3, 4, "3-4"), (5, 8, "5-8"), (9, 10**6, "9+")]
NMUT_BINS = [(3, 3, "3"), (4, 4, "4"), (5, 6, "5-6"), (7, 99, "7+")]


def miles(clones_tsv, pheno_csv, out):
    by = defaultdict(list)
    meta = {}
    for r in csv.DictReader(open(clones_tsv), delimiter="\t"):
        by[r["sample"]].append([int(g) for g in r["clone"].split("_")])
        meta[r["sample"]] = (int(r["n_cells"]), r["mutations"].split(";"))
    ph = {}
    for r in csv.DictReader(open(pheno_csv)):
        ph[r["Sample ID for dbGAP"]] = (r["Subject ID for dbGAP"], r["Dx"])
    rows = []
    for s, cl in by.items():
        ncell, muts = meta[s]
        m = len(muts)
        mut_cl = [c for c in cl if any(g > 0 for g in c)]
        if not mut_cl:
            continue
        pres = {tuple(int(g > 0) for g in c) for c in mut_cl}
        ntr = sum(1 for j in range(m) if all(c[j] > 0 for c in mut_cl))
        subj, dx = ph.get(s, ("NA", "NA"))
        rows.append({"sample": s, "subject": subj, "dx": dx, "n_cells": ncell, "n_mut": m,
                     "K": len(mut_cl), "K_p": len(pres), "n_truncal": ntr, "truncal": ntr / m})
    rows.sort(key=lambda r: r["sample"])
    write_tsv(out / "per_sample.tsv", rows)

    bt = []
    for kk in ("K", "K_p"):
        for b in bin_table(rows, kk, "truncal", MILES_BINS):
            bt.append({"clone_def": kk, **b})
    write_tsv(out / "truncal_by_clones.tsv", bt)

    one = {}
    for r in rows:
        key = r["subject"] if r["subject"] != "NA" else r["sample"]
        if key not in one or r["n_cells"] > one[key]["n_cells"]:
            one[key] = r
    one = list(one.values())
    aml = [r for r in rows if r["dx"] == "AML"]
    T = lambda rs, k="K": ([r[k] for r in rs], [r["truncal"] for r in rs])
    sp = [
        rho_row("A: truncal vs K (all samples)", *T(rows)),
        rho_row("A: truncal vs K_p (all samples)", *T(rows, "K_p")),
        rho_row("A: n_truncal vs K (all samples)", [r["K"] for r in rows], [r["n_truncal"] for r in rows]),
        rho_row("B: partial truncal vs K | n_mut, n_cells", *T(rows),
                covs=[[r["n_mut"] for r in rows], [r["n_cells"] for r in rows]]),
        rho_row("B: partial truncal vs K_p | n_mut, n_cells", *T(rows, "K_p"),
                covs=[[r["n_mut"] for r in rows], [r["n_cells"] for r in rows]]),
        rho_row("B: K vs n_mut", [r["K"] for r in rows], [r["n_mut"] for r in rows]),
        rho_row("B: K vs n_cells", [r["K"] for r in rows], [r["n_cells"] for r in rows]),
        rho_row("B: one sample per subject, truncal vs K", *T(one)),
        rho_row("B: AML only, truncal vs K", *T(aml)),
    ]
    for lo, hi, lab in NMUT_BINS:
        rs = [r for r in rows if lo <= r["n_mut"] <= hi]
        sp.append(rho_row(f"B: n_mut {lab}, truncal vs K", *T(rs)))
    write_tsv(out / "spearman.tsv", sp)
    return rows


# ---------------- Morita 2020 ----------------
MORITA_BINS = [(1, 1, "1"), (2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 10**6, "5+")]
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_xlsx(path):
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
            ss.append("".join(t.text or "" for t in si.iter("{%s}t" % NS["m"])))

    def ci(s):
        n = 0
        for ch in s:
            n = n * 26 + ord(ch) - 64
        return n
    out = []
    for r in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter("{%s}row" % NS["m"]):
        d = {}
        for c in r.findall("m:c", NS):
            v = c.find("m:v", NS)
            val = "" if v is None else (ss[int(v.text)] if c.get("t") == "s" else v.text)
            d[ci(re.match(r"[A-Z]+", c.get("r")).group(0))] = val
        out.append([d.get(i, "") for i in range(1, max(d, default=0) + 1)])
    return out


def morita(trees_tsv, xlsx, out):
    nodes = defaultdict(dict)  # label -> node_id -> (gene, parent)
    for r in csv.DictReader(open(trees_tsv), delimiter="\t"):
        nodes[r["label"]][int(r["Node_ID"])] = (r["gene"], int(r["Parent_ID"]))
    tab = read_xlsx(xlsx)
    hdr = [h.split("\n")[0].strip() for h in tab[0]]
    iS, iG, iB = hdr.index("sample ID"), hdr.index("gene"), hdr.index("bulk VAF")
    bulk = defaultdict(dict)
    for row in tab[1:]:
        if len(row) <= iB or not row[iS]:
            continue
        try:
            v = float(row[iB])
        except ValueError:
            continue
        g = row[iG].strip()
        bulk[row[iS].strip()][g] = max(v, bulk[row[iS].strip()].get(g, -1))
    rows = []
    for lab, nd in nodes.items():
        root = [i for i, (g, p) in nd.items() if g == "root"][0]
        kids = defaultdict(list)
        for i, (g, p) in nd.items():
            if i != root:
                kids[p].append(i)
        non_root = [i for i in nd if i != root]
        m = len(non_root)
        leaves = [i for i in non_root if not kids[i]]
        # def1: every node is a clone
        tr1 = 1 if len(kids[root]) == 1 else 0
        # def2: leaves are clones; trunk = chain from root to first branching
        chain = []
        cur = root
        while len(kids[cur]) == 1:
            cur = kids[cur][0]
            chain.append(cur)
        tr2 = len(chain)
        genes = [nd[i][0] for i in non_root]
        sid = lab.split("_", 1)[1]
        bv = bulk.get(sid, {})
        have = [g for g in genes if g in bv]
        bmax = max([bv[g] for g in have], default=0)
        bcl = [g for g in have if bmax > 0 and bv[g] >= 0.5 * bmax]
        rows.append({"tree": lab, "sample": sid, "n_mut": m, "K1": m, "truncal1": tr1 / m,
                     "K2": len(leaves), "n_truncal2": tr2, "truncal2": tr2 / m,
                     "trunk_genes": ";".join(nd[i][0] for i in chain) or "-",
                     "n_bulk_matched": len(have), "n_bulk_clonal": len(bcl),
                     "bulk_truncal": (len(bcl) / len(have)) if have else "",
                     "unmatched_genes": ";".join(g for g in genes if g not in bv) or "-"})
    rows.sort(key=lambda r: r["sample"])
    write_tsv(out / "per_patient.tsv", rows)

    bt = []
    for kk, yk in (("K2", "truncal2"), ("K1", "truncal1")):
        for b in bin_table(rows, kk, yk, MORITA_BINS):
            bt.append({"clone_def": kk, **b})
    wb = [r for r in rows if r["bulk_truncal"] != ""]
    for b in bin_table(wb, "K2", "bulk_truncal", MORITA_BINS):
        bt.append({"clone_def": "K2 (bulk truncal)", **b})
    write_tsv(out / "truncal_by_clones.tsv", bt)

    col = lambda rs, k: [r[k] for r in rs]
    sp = [
        rho_row("A def2: truncal2 vs K2", col(rows, "K2"), col(rows, "truncal2")),
        rho_row("A def2: n_truncal2 vs K2", col(rows, "K2"), col(rows, "n_truncal2")),
        rho_row("A def1 (definitional): truncal1 vs K1", col(rows, "K1"), col(rows, "truncal1")),
        rho_row("B def2: partial truncal2 vs K2 | n_mut", col(rows, "K2"), col(rows, "truncal2"),
                covs=[col(rows, "n_mut")]),
        rho_row("B: K2 vs n_mut", col(rows, "K2"), col(rows, "n_mut")),
        rho_row("C: bulk_truncal vs sc truncal2", col(wb, "truncal2"), col(wb, "bulk_truncal")),
        rho_row("C: bulk_truncal vs sc K2", col(wb, "K2"), col(wb, "bulk_truncal")),
        rho_row("C: partial bulk_truncal vs sc K2 | n_mut", col(wb, "K2"), col(wb, "bulk_truncal"),
                covs=[col(wb, "n_mut")]),
    ]
    write_tsv(out / "spearman.tsv", sp)
    d = [r["bulk_truncal"] - r["truncal2"] for r in wb]
    summ = [{"item": "patients", "value": len(rows)},
            {"item": "patients with >=1 bulk-matched gene", "value": len(wb)},
            {"item": "tree genes", "value": sum(r["n_mut"] for r in rows)},
            {"item": "tree genes without bulk VAF", "value": sum(r["n_mut"] - r["n_bulk_matched"] for r in rows)},
            {"item": "median sc truncal2 (bulk-matched patients)", "value": statistics.median(col(wb, "truncal2"))},
            {"item": "median bulk truncal", "value": statistics.median(col(wb, "bulk_truncal"))},
            {"item": "median (bulk - sc) truncal", "value": statistics.median(d)},
            {"item": "patients bulk > sc", "value": sum(x > 1e-9 for x in d)},
            {"item": "patients bulk = sc", "value": sum(abs(x) <= 1e-9 for x in d)},
            {"item": "patients bulk < sc", "value": sum(x < -1e-9 for x in d)}]
    write_tsv(out / "bulk_vs_sc_summary.tsv", summ)
    return rows


# ---------------- figure ----------------
def panel(rows, kkey, ykey, bins, x0, title, xlabel, col):
    W, H, L, T = 300, 230, 50, 40
    s = [f'<g transform="translate({x0},0)">',
         f'<text x="{L}" y="22" font-size="13" font-weight="bold">{title}</text>']
    for t in (0, 0.25, 0.5, 0.75, 1):
        y = T + H * (1 - t)
        s.append(f'<line x1="{L}" x2="{L+W}" y1="{y}" y2="{y}" stroke="#ddd"/>'
                 f'<text x="{L-6}" y="{y+4}" font-size="10" text-anchor="end">{t:.2f}</text>')
    nb = len(bins)
    rng = random.Random(1)
    for i, (lo, hi, lab) in enumerate(bins):
        cx = L + W * (i + 0.5) / nb
        ys = [r[ykey] for r in rows if lo <= r[kkey] <= hi]
        for y in ys:
            s.append(f'<circle cx="{cx + rng.uniform(-14, 14):.1f}" cy="{T + H * (1 - y):.1f}" r="2.6" '
                     f'fill="{col}" fill-opacity="0.45"/>')
        if ys:
            my = T + H * (1 - statistics.median(ys))
            s.append(f'<line x1="{cx-20}" x2="{cx+20}" y1="{my}" y2="{my}" stroke="#111" stroke-width="2.5"/>')
        s.append(f'<text x="{cx}" y="{T+H+16}" font-size="11" text-anchor="middle">{lab}</text>'
                 f'<text x="{cx}" y="{T+H+30}" font-size="9" fill="#666" text-anchor="middle">n={len(ys)}</text>')
    s.append(f'<text x="{L+W/2}" y="{T+H+48}" font-size="11" text-anchor="middle">{xlabel}</text>')
    s.append(f'<text transform="translate(14,{T+H/2}) rotate(-90)" font-size="11" text-anchor="middle">'
             f'truncal 比例</text></g>')
    return "\n".join(s)


def figure(out, body, width):
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="345" '
           f'font-family="Noto Sans CJK TC, sans-serif"><rect width="100%" height="100%" fill="white"/>'
           f'{body}<text x="10" y="340" font-size="9" fill="#666">黑線 = 中位數；點 = 每個樣本〔再分析〕</text></svg>')
    (out / "truncal_by_clones.svg").write_text(svg)


def main():
    mode, a, b, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    if mode == "miles":
        rows = miles(a, b, out)
        figure(out, panel(rows, "K", "truncal", MILES_BINS, 0, "Miles 2020（Tapestri panel）",
                          "非 WT clone 數 K（作者定義）", "#2a6fbb")
               + panel(rows, "K_p", "truncal", MILES_BINS, 380, "同上，不分 het／hom",
                       "相異突變組合數 K_p", "#7a52a8"), 760)
    else:
        rows = morita(a, b, out)
        wb = [r for r in rows if r["bulk_truncal"] != ""]
        figure(out, panel(rows, "K2", "truncal2", MORITA_BINS, 0, "Morita 2020 單細胞樹（def2）",
                          "葉節點數 K2", "#2a6fbb")
               + panel(wb, "K2", "bulk_truncal", MORITA_BINS, 380, "同一批病人的 bulk VAF 規則",
                       "葉節點數 K2（單細胞）", "#c0582b"), 760)


if __name__ == "__main__":
    main()
