#!/usr/bin/env python3
"""TRACERx421: truncal (clonal) mutation fraction vs number of subclones, with controls.

Re-analysis of open Frankell 2023 tables (Zenodo 7822002). Rules fixed before looking at results:
  inclusion: tumours with perc_subclonal and num_subclones present (tree built).
  truncal = 1 - perc_subclonal (perc_subclonal is a 0-1 fraction; checked against PyClone C/S counts).
  subclone bins: 0-2, 3-5, 6-9, 10-14, 15+.  region bins: 2, 3, 4, 5+ (regions = distinct regions
  in derived_tsv/cluster_ccf_region.tsv).
  A. truncal by subclone bin (median, P10-P90); Spearman rho + permutation (2,000, seed 1).
  B. controls: rho within region bins; within purity / TMB tertiles; partial Spearman controlling
     regions, purity, TMB; the *_bootstrapped columns (equal to the raw value in every 2-region
     tumour, fractional otherwise -> read as a 2-region-subsample average, not documented by authors);
     rho(num_subclones, clonal_tmb) = does the trunk itself shrink?
  C. tree shape: rho(truncal, branching_index / num_branches) within subclone bins, and partial
     Spearman controlling num_subclones + regions; polyclonal counted only.
  D. clonal driver count vs truncal and vs num_subclones (raw and partial on TMB + regions).
     num_clonal_drivers in the metrics table is 0 for all 401 tumours, so driver counts are taken from
     derived_tsv/mutation_table.tsv: DriverMut == TRUE and PyCloneClonal_SC == C (clonal) / S (subclonal).
  E. A, B-partial, D repeated in LUAD and LUSC.
Output: TSVs + one SVG.

Usage: python3 -I tools/tracerx_truncal_vs_subclones.py <metrics.tsv> <derived_tsv_dir> <out_dir>
"""
import csv
import math
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path

SUB_BINS = [(0, 2, "0-2"), (3, 5, "3-5"), (6, 9, "6-9"), (10, 14, "10-14"), (15, 10**6, "15+")]
REG_BINS = [(2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 99, "5+")]
N_PERM = 2000


def binlab(x, bins):
    for lo, hi, lab in bins:
        if lo <= x <= hi:
            return lab
    return None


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


def perm_p(a, b, rho, seed=1):
    rng = random.Random(seed)
    b2 = b[:]
    hits = 0
    for _ in range(N_PERM):
        rng.shuffle(b2)
        if abs(pearson(a, b2)) >= abs(rho) - 1e-12:
            hits += 1
    return (hits + 1) / (N_PERM + 1)


def spearman(a, b):
    if len(a) < 5:
        return float("nan"), float("nan")
    ra, rb = ranks(a), ranks(b)
    rho = pearson(ra, rb)
    return rho, perm_p(ra, rb, rho)


def ols_resid(y, covs):
    """Residuals of y on [1, covs...] by normal equations (small k)."""
    n = len(y)
    X = [[1.0] + [c[i] for c in covs] for i in range(n)]
    k = len(X[0])
    A = [[sum(X[r][i] * X[r][j] for r in range(n)) for j in range(k)] for i in range(k)]
    bvec = [sum(X[r][i] * y[r] for r in range(n)) for i in range(k)]
    # Gaussian elimination
    M = [A[i][:] + [bvec[i]] for i in range(k)]
    for c in range(k):
        p = max(range(c, k), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(k):
            if r != c and M[c][c]:
                f = M[r][c] / M[c][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(k + 1)]
    beta = [M[i][k] / M[i][i] if M[i][i] else 0.0 for i in range(k)]
    return [y[r] - sum(beta[j] * X[r][j] for j in range(k)) for r in range(n)]


def partial_spearman(a, b, covs):
    if len(a) < 10:
        return float("nan"), float("nan")
    rc = [ranks(c) for c in covs]
    ea = ols_resid(ranks(a), rc)
    eb = ols_resid(ranks(b), rc)
    rho = pearson(ea, eb)
    return rho, perm_p(ea, eb, rho)


def fnum(s):
    if s in ("", "NA", None):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def load(metrics, derived):
    hist = {r["tumour_id"]: r["histology_3"] for r in csv.DictReader(open(derived / "tumour_histology.tsv"), delimiter="\t")}
    drv = defaultdict(lambda: {"C": 0, "S": 0})
    for r in csv.DictReader(open(derived / "mutation_table.tsv"), delimiter="\t"):
        if r["DriverMut"] == "TRUE" and r["PyCloneClonal_SC"] in ("C", "S"):
            drv[r["tumour_id"]][r["PyCloneClonal_SC"]] += 1
    regs = defaultdict(set)
    for r in csv.DictReader(open(derived / "cluster_ccf_region.tsv"), delimiter="\t"):
        regs[r["tumour_id"]].add(r["region"])
    rows = []
    for r in csv.DictReader(open(metrics), delimiter="\t"):
        ps, ns = fnum(r["perc_subclonal"]), fnum(r["num_subclones"])
        if ps is None or ns is None:
            continue
        t = r["tumour_id"]
        ct, st = fnum(r["clonal_tmb"]), fnum(r["subclonal_tmb"])
        rows.append({
            "id": t, "hist": hist.get(t, "NA"), "regions": len(regs.get(t, ())),
            "truncal": 1 - ps, "nsub": ns,
            "truncal_bs": (1 - fnum(r["perc_subclonal_bootstrapped"])) if fnum(r["perc_subclonal_bootstrapped"]) is not None else None,
            "nsub_bs": fnum(r["num_subclones_bootstrapped"]),
            "bi": fnum(r["branching_index"]), "nbr": fnum(r["num_branches"]),
            "poly": r["polyclonal"], "tmb": fnum(r["TMB"]), "purity": fnum(r["purity"]),
            "clonal_n": ct, "subclonal_n": st,
            "cdrv": float(drv[t]["C"]), "sdrv": float(drv[t]["S"]),
        })
    return rows


def sel(rows, *keys):
    return [r for r in rows if all(r[k] is not None for k in keys)]


def corr_row(label, subset, x, y, rows_out, covs=None):
    s = sel(subset, x, y, *(covs or []))
    if covs:
        rho, p = partial_spearman([r[x] for r in s], [r[y] for r in s], [[r[c] for r in s] for c in covs])
    else:
        rho, p = spearman([r[x] for r in s], [r[y] for r in s])
    rows_out.append([label, x, y, "+".join(covs) if covs else "-", len(s),
                     f"{rho:.3f}" if not math.isnan(rho) else "NA", f"{p:.4f}" if not math.isnan(p) else "NA"])


def tertile_labels(rows, key):
    vals = sorted(r[key] for r in rows)
    t1, t2 = q(vals, 1 / 3), q(vals, 2 / 3)
    return lambda v: "low" if v <= t1 else ("mid" if v <= t2 else "high")


def group_table(rows, label, out):
    by = defaultdict(list)
    for r in rows:
        by[binlab(r["nsub"], SUB_BINS)].append(r)
    for _, _, g in SUB_BINS:
        xs = by.get(g, [])
        if not xs:
            out.append([label, g, 0, "NA", "NA", "NA", "NA", "NA"])
            continue
        tr = [r["truncal"] for r in xs]
        cn = [r["clonal_n"] for r in xs if r["clonal_n"] is not None]
        sn = [r["subclonal_n"] for r in xs if r["subclonal_n"] is not None]
        out.append([label, g, len(xs), f"{statistics.median(tr):.3f}", f"{q(tr, .1):.3f}", f"{q(tr, .9):.3f}",
                    f"{statistics.median(cn):.0f}" if cn else "NA", f"{statistics.median(sn):.0f}" if sn else "NA"])


def write(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def svg(rows, path):
    """Median truncal fraction by subclone bin, one line per region bin (n>=10 points only)."""
    W, H, L, R, T, B = 800, 440, 70, 210, 40, 60
    pw, ph = W - L - R, H - T - B
    cols = {"2": "#2f6db5", "3": "#e07b39", "4": "#3a9a5b", "5+": "#b0407a", "all": "#333333"}
    xs = [g for _, _, g in SUB_BINS]
    xpos = {g: L + pw * (i + 0.5) / len(xs) for i, g in enumerate(xs)}
    ypos = lambda v: T + ph * (1 - v)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif">',
         f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
         f'<text x="{L}" y="24" font-size="15" font-weight="bold">TRACERx421: median truncal fraction vs number of subclones</text>']
    for v in [0, .25, .5, .75, 1]:
        o.append(f'<line x1="{L}" x2="{L+pw}" y1="{ypos(v)}" y2="{ypos(v)}" stroke="#dddddd"/>')
        o.append(f'<text x="{L-8}" y="{ypos(v)+4}" font-size="12" text-anchor="end">{v:.2f}</text>')
    for g in xs:
        o.append(f'<text x="{xpos[g]}" y="{T+ph+20}" font-size="12" text-anchor="middle">{g}</text>')
    o.append(f'<text x="{L+pw/2}" y="{H-12}" font-size="13" text-anchor="middle">number of subclones (num_subclones)</text>')
    o.append(f'<text x="18" y="{T+ph/2}" font-size="13" text-anchor="middle" transform="rotate(-90 18 {T+ph/2})">truncal fraction (1 - perc_subclonal)</text>')
    series = [("all", rows)] + [(lab, [r for r in rows if binlab(r["regions"], REG_BINS) == lab]) for _, _, lab in REG_BINS]
    for k, (lab, sub) in enumerate(series):
        pts = []
        for g in xs:
            v = [r["truncal"] for r in sub if binlab(r["nsub"], SUB_BINS) == g]
            if len(v) >= 10:
                pts.append((xpos[g], ypos(statistics.median(v))))
        width = 3.5 if lab == "all" else 2
        dash = ' stroke-dasharray="6 4"' if lab == "all" else ""
        if len(pts) > 1:
            o.append(f'<polyline fill="none" stroke="{cols[lab]}" stroke-width="{width}"{dash} points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')
        for x, y in pts:
            o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{cols[lab]}"/>')
        ly = T + 20 + k * 22
        o.append(f'<line x1="{L+pw+15}" x2="{L+pw+40}" y1="{ly}" y2="{ly}" stroke="{cols[lab]}" stroke-width="{width}"{dash}/>')
        name = "all tumours" if lab == "all" else f"{lab} regions"
        o.append(f'<text x="{L+pw+46}" y="{ly+4}" font-size="12">{name} (n={len(sub)})</text>')
    o.append(f'<text x="{L+pw+15}" y="{T+20+5*22+10}" font-size="11" fill="#666">points with n&lt;10 hidden</text>')
    o.append("</svg>")
    Path(path).write_text("\n".join(o))


def main():
    metrics, derived, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    rows = load(metrics, derived)

    # A + absolute counts, overall / per region bin / per histology
    gt = []
    group_table(rows, "all", gt)
    for _, _, lab in REG_BINS:
        group_table([r for r in rows if binlab(r["regions"], REG_BINS) == lab], f"regions={lab}", gt)
    for h in ("LUAD", "LUSC"):
        group_table([r for r in rows if r["hist"] == h], h, gt)
    write(out / "truncal_by_subclones.tsv",
          ["stratum", "subclones", "n", "median_truncal", "p10", "p90", "median_clonal_n", "median_subclonal_n"], gt)

    cr = []
    for lab, sub in [("all", rows), ("LUAD", [r for r in rows if r["hist"] == "LUAD"]),
                     ("LUSC", [r for r in rows if r["hist"] == "LUSC"])]:
        # A
        corr_row(lab, sub, "nsub", "truncal", cr)
        # B
        corr_row(lab, sub, "regions", "nsub", cr)
        corr_row(lab, sub, "regions", "truncal", cr)
        corr_row(lab, sub, "nsub", "truncal", cr, ["regions"])
        corr_row(lab, sub, "nsub", "truncal", cr, ["regions", "purity", "tmb"])
        corr_row(lab, sub, "nsub_bs", "truncal_bs", cr)
        corr_row(lab, sub, "nsub", "clonal_n", cr)
        corr_row(lab, sub, "nsub", "clonal_n", cr, ["regions", "purity"])
        corr_row(lab, sub, "nsub", "subclonal_n", cr, ["regions", "purity"])
        # C
        corr_row(lab, sub, "bi", "truncal", cr)
        corr_row(lab, sub, "bi", "truncal", cr, ["nsub", "regions"])
        corr_row(lab, sub, "nbr", "truncal", cr, ["nsub", "regions"])
        # D
        corr_row(lab, sub, "cdrv", "truncal", cr)
        corr_row(lab, sub, "cdrv", "nsub", cr)
        corr_row(lab, sub, "cdrv", "truncal", cr, ["tmb", "regions"])
        corr_row(lab, sub, "cdrv", "nsub", cr, ["tmb", "regions"])
    write(out / "spearman.tsv", ["subset", "x", "y", "controls", "n", "rho", "perm_p"], cr)

    # B strata: within region bins, purity and TMB tertiles
    st = []
    for name, fn in [("regions", lambda r: binlab(r["regions"], REG_BINS)),
                     ("purity_tertile", tertile_labels(sel(rows, "purity"), "purity")),
                     ("tmb_tertile", tertile_labels(sel(rows, "tmb"), "tmb"))]:
        key = {"regions": "regions", "purity_tertile": "purity", "tmb_tertile": "tmb"}[name]
        by = defaultdict(list)
        for r in sel(rows, key):
            by[fn(r[key]) if name != "regions" else fn(r)].append(r)
        for lev in sorted(by):
            corr_row(f"{name}={lev}", by[lev], "nsub", "truncal", st)
            corr_row(f"{name}={lev}", by[lev], "nsub", "clonal_n", st)
    write(out / "spearman_strata.tsv", ["stratum", "x", "y", "controls", "n", "rho", "perm_p"], st)

    # C within subclone bins
    cs = []
    for _, _, g in SUB_BINS:
        sub = [r for r in rows if binlab(r["nsub"], SUB_BINS) == g]
        corr_row(f"subclones={g}", sub, "bi", "truncal", cs)
        corr_row(f"subclones={g}", sub, "nbr", "truncal", cs)
    poly = defaultdict(int)
    for r in rows:
        poly[r["poly"]] += 1
    cs.append(["polyclonal_counts", "-", "-", "-", sum(poly.values()), ";".join(f"{k}:{v}" for k, v in sorted(poly.items())), "NA"])
    write(out / "shape_within_subclone_bins.tsv", ["stratum", "x", "y", "controls", "n", "rho", "perm_p"], cs)

    # D medians by clonal-driver count
    dt = []
    by = defaultdict(list)
    for r in sel(rows, "cdrv"):
        by["3+" if r["cdrv"] >= 3 else str(int(r["cdrv"]))].append(r)
    for g in ["0", "1", "2", "3+"]:
        xs = by.get(g, [])
        if xs:
            dt.append([g, len(xs), f"{statistics.median(r['truncal'] for r in xs):.3f}",
                       f"{statistics.median(r['nsub'] for r in xs):.1f}", f"{statistics.median(r['tmb'] for r in xs if r['tmb'] is not None):.0f}"])
    write(out / "by_clonal_drivers.tsv", ["clonal_drivers", "n", "median_truncal", "median_subclones", "median_TMB"], dt)

    svg(rows, out / "truncal_by_subclones_regions.svg")
    print(f"tumours used: {len(rows)}")


if __name__ == "__main__":
    main()
