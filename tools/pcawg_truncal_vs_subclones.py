#!/usr/bin/env python3
"""PCAWG: is the clonal (truncal) SNV fraction related to the number of detected subclones, after controls?

Re-analysis of the open PCAWG table (Dentro 2021 consensus). Rules fixed before looking at results:
  - preferred aliquot only, nrpcc >= 10 (Dentro 2021 powered cutoff); subclone groups 0, 1, 2, 3+.
  A. ratio by subclone group, overall and within nrpcc bins [10,20), [20,40), [40,inf)  (detection power)
  B. ratio by subclone group within total-SNV tertiles                                   (mutation burden)
  C. median absolute clonal and subclonal SNV counts by subclone group                   (where the change comes from)
  D. Spearman rho(num_subclones, ratio) within each histology with n >= 30;
     permutation p (2,000 shuffles, seed 1)                                              (cancer type)
  E. Spearman rho(num_subclones, clonal SNV count) within histology, same rule            (does the trunk itself shrink?)
Output: TSVs + one SVG (median ratio by group, per nrpcc bin).

Usage: python3 -I tools/pcawg_truncal_vs_subclones.py <table> <out_dir>
"""
import csv
import random
import statistics
import sys
from pathlib import Path

GROUPS = ["0", "1", "2", "3+"]
NRPCC_BINS = [(10, 20, "10-20"), (20, 40, "20-40"), (40, 1e9, "40+")]


def q(xs, p):
    xs = sorted(xs)
    pos = p * (len(xs) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (pos - lo)


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def pearson(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    return num / den if den else 0.0


def spearman_perm(a, b, n_perm=2000, seed=1):
    ra, rb = ranks(a), ranks(b)
    rho = pearson(ra, rb)
    rng = random.Random(seed)
    rb2 = rb[:]
    hits = 0
    for _ in range(n_perm):
        rng.shuffle(rb2)
        if abs(pearson(ra, rb2)) >= abs(rho) - 1e-12:
            hits += 1
    return rho, (hits + 1) / (n_perm + 1)


def grp(n):
    return "3+" if n >= 3 else str(n)


def load(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["is_preferred"] not in ("TRUE", "True", "true", "1"):
                continue
            try:
                c, s, nr = float(r["num_clonal_snvs"]), float(r["num_subclonal_snvs"]), float(r["nrpcc"])
                ns = int(float(r["num_subclones"]))
            except (ValueError, KeyError):
                continue
            if nr < 10 or c + s <= 0:
                continue
            rows.append(dict(hist=r["histology_abbreviation"], clonal=c, sub=s, tot=c + s,
                             ratio=c / (c + s), nrpcc=nr, ns=ns, g=grp(ns)))
    return rows


def by_group(rows, label, stratum, out):
    for g in GROUPS:
        xs = [r["ratio"] for r in rows if r["g"] == g]
        if xs:
            out.append([label, stratum, g, len(xs), f"{statistics.median(xs):.3f}",
                        f"{q(xs, .1):.3f}", f"{q(xs, .9):.3f}"])


def write(path, header, rows):
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


def svg(path, tab):
    # tab rows: [analysis, stratum, group, n, median, p10, p90]; plot analysis A, one line per stratum
    W, H, L, R, T, B = 760, 420, 80, 160, 30, 60
    X = lambda i: L + i * (W - L - R) / 3
    Y = lambda v: T + (1 - v) * (H - T - B)
    cols = {"all": "#1F2A37", "10-20": "#2EA57F", "20-40": "#2C5F9E", "40+": "#D23A2E"}
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="14">',
         f'<rect width="{W}" height="{H}" fill="#FBFBF8"/>']
    for v in (0, .25, .5, .75, 1):
        s.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(v)}" y2="{Y(v)}" stroke="#DDD"/>'
                 f'<text x="{L-8}" y="{Y(v)+5}" text-anchor="end">{v:.2f}</text>')
    for i, g in enumerate(GROUPS):
        s.append(f'<text x="{X(i)}" y="{H-B+24}" text-anchor="middle">{g}</text>')
    s.append(f'<text x="{(L+W-R)/2}" y="{H-12}" text-anchor="middle">number of detected subclones</text>')
    s.append(f'<text x="18" y="{(T+H-B)/2}" transform="rotate(-90 18 {(T+H-B)/2})" text-anchor="middle">median clonal SNV fraction</text>')
    for k, (st, c) in enumerate(cols.items()):
        pts = [(GROUPS.index(r[2]), float(r[4])) for r in tab if r[0] == "A" and r[1] == st and int(r[3]) >= 10]
        if not pts:
            continue
        s.append('<polyline fill="none" stroke="%s" stroke-width="3" points="%s"/>' %
                 (c, " ".join(f"{X(i)},{Y(v)}" for i, v in pts)))
        for i, v in pts:
            s.append(f'<circle cx="{X(i)}" cy="{Y(v)}" r="5" fill="{c}"/>')
        s.append(f'<rect x="{W-R+20}" y="{T+10+k*24}" width="18" height="4" fill="{c}"/>'
                 f'<text x="{W-R+44}" y="{T+16+k*24}">{"all" if st=="all" else "nrpcc "+st}</text>')
    s.append("</svg>")
    Path(path).write_text("\n".join(s))


def main():
    table, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rows = load(table)
    print("samples", len(rows))

    tab = []
    by_group(rows, "A", "all", tab)
    for lo, hi, lab in NRPCC_BINS:
        by_group([r for r in rows if lo <= r["nrpcc"] < hi], "A", lab, tab)
    t1, t2 = q([r["tot"] for r in rows], 1 / 3), q([r["tot"] for r in rows], 2 / 3)
    for lab, f in (("low", lambda r: r["tot"] < t1), ("mid", lambda r: t1 <= r["tot"] < t2),
                   ("high", lambda r: r["tot"] >= t2)):
        by_group([r for r in rows if f(r)], "B", f"burden_{lab}", tab)
    write(out / "ratio_by_subclones.tsv", ["analysis", "stratum", "subclones", "n", "median", "p10", "p90"], tab)

    cnt = []
    for g in GROUPS:
        sel = [r for r in rows if r["g"] == g]
        cnt.append([g, len(sel), f"{statistics.median(r['clonal'] for r in sel):.0f}",
                    f"{statistics.median(r['sub'] for r in sel):.0f}",
                    f"{statistics.median(r['tot'] for r in sel):.0f}"])
    write(out / "counts_by_subclones.tsv", ["subclones", "n", "median_clonal_snvs", "median_subclonal_snvs",
                                             "median_total_snvs"], cnt)

    hist = {}
    for r in rows:
        hist.setdefault(r["hist"], []).append(r)
    rt = []
    for h, rs in sorted(hist.items()):
        if len(rs) < 30:
            continue
        ns = [r["ns"] for r in rs]
        rho_r, p_r = spearman_perm(ns, [r["ratio"] for r in rs])
        rho_c, p_c = spearman_perm(ns, [r["clonal"] for r in rs])
        rt.append([h, len(rs), f"{rho_r:.3f}", f"{p_r:.4f}", f"{rho_c:.3f}", f"{p_c:.4f}"])
    write(out / "within_histology_spearman.tsv",
          ["histology", "n", "rho_subclones_vs_ratio", "perm_p_ratio", "rho_subclones_vs_clonal_count",
           "perm_p_clonal"], rt)
    neg = sum(float(r[2]) < 0 for r in rt)
    sig = sum(float(r[2]) < 0 and float(r[3]) < 0.05 for r in rt)
    print(f"histologies n>=30: {len(rt)}; rho<0: {neg}; rho<0 & p<0.05: {sig}")
    svg(out / "ratio_by_subclones_nrpcc.svg", tab)


if __name__ == "__main__":
    main()
