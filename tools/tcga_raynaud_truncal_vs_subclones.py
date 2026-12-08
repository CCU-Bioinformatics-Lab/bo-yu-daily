#!/usr/bin/env python3
"""TCGA (Raynaud 2018, PLoS Genet S1 Table): clonal mutation fraction vs number of clones, with controls.

Single-sample WES, PhyloWGS (weighted mean over top 50 trees). Re-analysis; rules fixed before looking:
  inclusion: clonal + subclonal >= 20 mutations; all tumour types.
  truncal = clonal / (clonal + subclonal); subclones = number_of_clones - 1 (root = clonal clone).
  clone bins (weighted mean, rounded): 1, 2, 3, 4, 5+  (= 0, 1, 2, 3, 4+ subclones).
  A. truncal by clone bin (median, P10-P90); Spearman rho + permutation (2,000, seed 1).
  B. controls: mean RMS (mean reads at mutated sites, = depth), total mutations, curated TCGA purity:
     tertile strata + partial Spearman controlling all three; rho(clones, clonal count) and partial.
  C. Tree score (0 = linear; authors' definition) vs truncal: within clone bins and partial on clones.
  D. within tumour type (n >= 30): rho(clones, truncal), rho(clones, clonal count).
  (no driver or region columns -> no D-driver / region analysis)
Output: TSVs + one SVG.

Usage: python3 -I tools/tcga_raynaud_truncal_vs_subclones.py <S1_table.tsv> <out_dir>
"""
import csv
import importlib.util
import statistics
import sys
from collections import defaultdict
from pathlib import Path

_spec = importlib.util.spec_from_file_location("tx", Path(__file__).with_name("tracerx_truncal_vs_subclones.py"))
tx = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tx)

CLONE_BINS = [(0, 1.5, "1"), (1.5, 2.5, "2"), (2.5, 3.5, "3"), (3.5, 4.5, "4"), (4.5, 1e9, "5+")]


def cbin(x):
    for lo, hi, lab in CLONE_BINS:
        if lo <= x < hi:
            return lab


def load(path):
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        c, s = tx.fnum(r["number of clonal mutations"]), tx.fnum(r["number of subclonal mutations"])
        k = tx.fnum(r["number of clones"])
        if c is None or s is None or k is None or c + s < 20:
            continue
        rows.append({"id": r["sample_name"], "type": r["tumor type"], "truncal": c / (c + s), "clones": k,
                     "clonal_n": c, "subclonal_n": s, "tot": c + s, "rms": tx.fnum(r["mean RMS"]),
                     "purity": tx.fnum(r["TCGA purity (curated)"]), "ts": tx.fnum(r["Tree score"])})
    return rows


def groups(rows, label, out):
    by = defaultdict(list)
    for r in rows:
        by[cbin(r["clones"])].append(r)
    for _, _, g in CLONE_BINS:
        xs = by.get(g, [])
        if not xs:
            out.append([label, g, 0] + ["NA"] * 5)
            continue
        tr = [r["truncal"] for r in xs]
        out.append([label, g, len(xs), f"{statistics.median(tr):.3f}", f"{tx.q(tr, .1):.3f}", f"{tx.q(tr, .9):.3f}",
                    f"{statistics.median(r['clonal_n'] for r in xs):.0f}", f"{statistics.median(r['subclonal_n'] for r in xs):.0f}"])


def svg(rows, path):
    W, H, L, R, T, B = 800, 440, 70, 210, 40, 60
    pw, ph = W - L - R, H - T - B
    xs = [g for _, _, g in CLONE_BINS]
    xpos = {g: L + pw * (i + 0.5) / len(xs) for i, g in enumerate(xs)}
    ypos = lambda v: T + ph * (1 - v)
    rt = tx.tertile_labels(rows, "rms")
    series = [("all", "#333333", rows)] + [(f"depth {lev}", col, [r for r in rows if rt(r["rms"]) == lev])
                                           for lev, col in [("low", "#2f6db5"), ("mid", "#e07b39"), ("high", "#3a9a5b")]]
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif">',
         f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
         f'<text x="{L}" y="24" font-size="15" font-weight="bold">TCGA (Raynaud 2018): median clonal fraction vs number of clones</text>']
    for v in [0, .25, .5, .75, 1]:
        o.append(f'<line x1="{L}" x2="{L+pw}" y1="{ypos(v)}" y2="{ypos(v)}" stroke="#dddddd"/>')
        o.append(f'<text x="{L-8}" y="{ypos(v)+4}" font-size="12" text-anchor="end">{v:.2f}</text>')
    for g in xs:
        o.append(f'<text x="{xpos[g]}" y="{T+ph+20}" font-size="12" text-anchor="middle">{g}</text>')
    o.append(f'<text x="{L+pw/2}" y="{H-12}" font-size="13" text-anchor="middle">number of clones incl. clonal root (PhyloWGS weighted mean, rounded)</text>')
    o.append(f'<text x="18" y="{T+ph/2}" font-size="13" text-anchor="middle" transform="rotate(-90 18 {T+ph/2})">clonal fraction</text>')
    for k, (lab, col, sub) in enumerate(series):
        pts = []
        for g in xs:
            v = [r["truncal"] for r in sub if cbin(r["clones"]) == g]
            if len(v) >= 10:
                pts.append((xpos[g], ypos(statistics.median(v))))
        width = 3.5 if lab == "all" else 2
        dash = ' stroke-dasharray="6 4"' if lab == "all" else ""
        o.append(f'<polyline fill="none" stroke="{col}" stroke-width="{width}"{dash} points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')
        for x, y in pts:
            o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{col}"/>')
        ly = T + 20 + k * 22
        o.append(f'<line x1="{L+pw+15}" x2="{L+pw+40}" y1="{ly}" y2="{ly}" stroke="{col}" stroke-width="{width}"{dash}/>')
        o.append(f'<text x="{L+pw+46}" y="{ly+4}" font-size="12">{"all samples" if lab == "all" else lab} (n={len(sub)})</text>')
    o.append(f'<text x="{L+pw+15}" y="{T+20+4*22+10}" font-size="11" fill="#666">points with n&lt;10 hidden</text>')
    o.append("</svg>")
    Path(path).write_text("\n".join(o))


def main():
    rows = load(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)

    gt = []
    groups(rows, "all", gt)
    for key, name in [("rms", "depth"), ("tot", "mutations"), ("purity", "purity")]:
        sub = tx.sel(rows, key)
        lab = tx.tertile_labels(sub, key)
        for lev in ("low", "mid", "high"):
            groups([r for r in sub if lab(r[key]) == lev], f"{name}={lev}", gt)
    tx.write(out / "clonal_by_clones.tsv",
             ["stratum", "clones", "n", "median_clonal_frac", "p10", "p90", "median_clonal_n", "median_subclonal_n"], gt)

    cr = []
    tx.corr_row("all", rows, "clones", "truncal", cr)
    tx.corr_row("all", rows, "clones", "truncal", cr, ["rms", "tot", "purity"])
    tx.corr_row("all", rows, "clones", "clonal_n", cr)
    tx.corr_row("all", rows, "clones", "clonal_n", cr, ["rms", "purity"])
    tx.corr_row("all", rows, "clones", "subclonal_n", cr, ["rms", "purity"])
    tx.corr_row("all", rows, "rms", "clones", cr)
    tx.corr_row("all", rows, "ts", "truncal", cr)
    tx.corr_row("all", rows, "ts", "truncal", cr, ["clones"])
    for key, name in [("rms", "depth"), ("tot", "mutations"), ("purity", "purity")]:
        sub = tx.sel(rows, key)
        lab = tx.tertile_labels(sub, key)
        for lev in ("low", "mid", "high"):
            tx.corr_row(f"{name}={lev}", [r for r in sub if lab(r[key]) == lev], "clones", "truncal", cr)
    for _, _, g in CLONE_BINS[1:]:
        tx.corr_row(f"clones={g}", [r for r in rows if cbin(r["clones"]) == g], "ts", "truncal", cr)
    tx.write(out / "spearman.tsv", ["subset", "x", "y", "controls", "n", "rho", "perm_p"], cr)

    ht = []
    by = defaultdict(list)
    for r in rows:
        by[r["type"]].append(r)
    for t in sorted(by):
        if len(by[t]) >= 30:
            tx.corr_row(t, by[t], "clones", "truncal", ht)
            tx.corr_row(t, by[t], "clones", "clonal_n", ht)
    tx.write(out / "within_type_spearman.tsv", ["tumor_type", "x", "y", "controls", "n", "rho", "perm_p"], ht)

    svg(rows, out / "clonal_by_clones_depth.svg")
    print(f"samples used: {len(rows)}")


if __name__ == "__main__":
    main()
