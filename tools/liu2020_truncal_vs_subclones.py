#!/usr/bin/env python3
"""Liu 2020 (Nat Commun, prostate, 20 single-region pipelines): clonal fraction vs number of clones,
between samples and WITHIN the same sample across pipelines (biology fixed -> method effect only).

Re-analysis; rules fixed before looking at results:
  input: Supplementary Data 01-20 (SingleRegionReconstruction_<SNV caller>-<CNA caller>-<reconstruction>),
         converted to TSV. PhyloWGS files: Subclones (incl. clonal root), Clonal.SNVs or Trunk.SNVs (fraction),
         Num.SNVs. PyClone/DPClust/sciClone files: n_clusters, clonal_snv (fraction = highest-CP cluster), total_snvs.
  inclusion: numeric clones and clonal fraction, total SNVs >= 20.
  clone bins 1, 2, 3, 4+.
  A. per pipeline: Spearman rho(clones, clonal fraction) across samples; pooled medians by clone bin.
  W. within-sample: ranks of clones and of clonal fraction taken within each sample (across pipelines),
     centred by the sample mean, pooled Pearson; permutation = shuffle clonal fraction within each sample
     (2,000, seed 1). Samples need >= 10 valid pipelines. Same for clonal count (= fraction x total SNVs).
     Repeated within the MuTect-only and SomaticSniper-only pipelines (SNV set closer; CNA caller and
     reconstruction vary). Also: share of samples whose own across-pipeline rho < 0 (samples with
     variation in both).
  POST-HOC (added after seeing W, labelled as such): W repeated without clones == 1 rows (fraction = 1 by
     definition), min 5 pipelines (all) / 3 (MuTect-only).
  B. between-sample: per-sample mean clones and mean clonal fraction across pipelines, Spearman + perm.
Output: TSVs + one SVG.

Usage: python3 -I tools/liu2020_truncal_vs_subclones.py <tsv_single_dir> <out_dir>
"""
import csv
import importlib.util
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path

_spec = importlib.util.spec_from_file_location("tx", Path(__file__).with_name("tracerx_truncal_vs_subclones.py"))
tx = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tx)

BINS = ["1", "2", "3", "4+"]


def cbin(k):
    return "4+" if k >= 4 else str(int(k))


def load(d):
    rows = []
    for sub in sorted(Path(d).iterdir()):
        name = sub.name.split("_SingleRegionReconstruction_")[1]
        snv_caller = name.split("-")[0]
        f = next(sub.glob("1_*.tsv"))
        for r in csv.DictReader(open(f), delimiter="\t"):
            if "Subclones" in r:
                k, fr, tot = tx.fnum(r["Subclones"]), tx.fnum(r.get("Clonal.SNVs", r.get("Trunk.SNVs"))), tx.fnum(r["Num.SNVs"])
                sid = r["Sample"]
            else:
                k, fr, tot = tx.fnum(r["n_clusters"]), tx.fnum(r["clonal_snv"]), tx.fnum(r["total_snvs"])
                sid = r["sample"]
            if k is None or fr is None or tot is None or tot < 20 or k < 1:
                continue
            rows.append({"sample": sid, "pipe": name, "caller": snv_caller, "clones": k, "frac": fr,
                         "clonal_n": fr * tot, "tot": tot})
    return rows


def within(rows, ykey, min_pipes=10, seed=1):
    by = defaultdict(list)
    for r in rows:
        by[r["sample"]].append(r)
    groups = [g for g in by.values() if len(g) >= min_pipes]
    xs, ys, gidx = [], [], []
    neg = tested = 0
    for gi, g in enumerate(groups):
        rx, ry = tx.ranks([r["clones"] for r in g]), tx.ranks([r[ykey] for r in g])
        mx, my = statistics.fmean(rx), statistics.fmean(ry)
        xs += [v - mx for v in rx]
        ys += [v - my for v in ry]
        gidx += [gi] * len(g)
        if len(set(rx)) > 1 and len(set(ry)) > 1:
            tested += 1
            if tx.pearson(rx, ry) < 0:
                neg += 1
    rho = tx.pearson(xs, ys)
    # within-sample permutation
    rng = random.Random(seed)
    spans = defaultdict(list)
    for i, gi in enumerate(gidx):
        spans[gi].append(i)
    hits = 0
    for _ in range(tx.N_PERM):
        y2 = ys[:]
        for idx in spans.values():
            vals = [ys[i] for i in idx]
            rng.shuffle(vals)
            for i, v in zip(idx, vals):
                y2[i] = v
        if abs(tx.pearson(xs, y2)) >= abs(rho) - 1e-12:
            hits += 1
    return len(groups), len(xs), rho, (hits + 1) / (tx.N_PERM + 1), neg, tested


def svg(rows, path):
    """Within-sample view: for each sample, clonal fraction by clone bin minus the sample's mean fraction."""
    W, H, L, R, T, B = 800, 440, 80, 210, 40, 60
    pw, ph = W - L - R, H - T - B
    xpos = {g: L + pw * (i + 0.5) / len(BINS) for i, g in enumerate(BINS)}
    lo, hi = -0.6, 0.6
    ypos = lambda v: T + ph * (hi - v) / (hi - lo)
    by = defaultdict(list)
    for r in rows:
        by[r["sample"]].append(r)
    dev = defaultdict(list)
    for g in by.values():
        if len(g) < 10:
            continue
        m = statistics.fmean(r["frac"] for r in g)
        for r in g:
            dev[cbin(r["clones"])].append(r["frac"] - m)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif">',
         f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
         f'<text x="{L}" y="24" font-size="15" font-weight="bold">Liu 2020 (same tumour, 20 pipelines): clonal fraction vs clones</text>']
    for v in [-0.6, -0.3, 0, 0.3, 0.6]:
        o.append(f'<line x1="{L}" x2="{L+pw}" y1="{ypos(v)}" y2="{ypos(v)}" stroke="{"#999999" if v == 0 else "#dddddd"}"/>')
        o.append(f'<text x="{L-8}" y="{ypos(v)+4}" font-size="12" text-anchor="end">{v:+.1f}</text>')
    for g in BINS:
        d = dev.get(g, [])
        x = xpos[g]
        o.append(f'<text x="{x}" y="{T+ph+20}" font-size="12" text-anchor="middle">{g} (n={len(d)})</text>')
        if len(d) >= 10:
            q1, q2, q3 = tx.q(d, .25), tx.q(d, .5), tx.q(d, .75)
            o.append(f'<rect x="{x-30}" y="{ypos(q3):.1f}" width="60" height="{ypos(q1)-ypos(q3):.1f}" fill="#2f6db5" fill-opacity="0.25" stroke="#2f6db5"/>')
            o.append(f'<line x1="{x-30}" x2="{x+30}" y1="{ypos(q2):.1f}" y2="{ypos(q2):.1f}" stroke="#2f6db5" stroke-width="3"/>')
    o.append(f'<text x="{L+pw/2}" y="{H-12}" font-size="13" text-anchor="middle">number of clones incl. clonal cluster (this pipeline, this tumour)</text>')
    o.append(f'<text x="20" y="{T+ph/2}" font-size="13" text-anchor="middle" transform="rotate(-90 20 {T+ph/2})">clonal fraction minus tumour mean</text>')
    o.append(f'<text x="{L+pw+15}" y="{T+30}" font-size="12">box = IQR, bar = median</text>')
    o.append(f'<text x="{L+pw+15}" y="{T+50}" font-size="12">tumours with &gt;=10 valid pipelinesgt;=10 pipelines per tumour</text>')
    o.append("</svg>")
    Path(path).write_text("\n".join(o))


def main():
    rows = load(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)

    pt = []
    for p in sorted({r["pipe"] for r in rows}):
        tx.corr_row(p, [r for r in rows if r["pipe"] == p], "clones", "frac", pt)
    tx.write(out / "per_pipeline_spearman.tsv", ["pipeline", "x", "y", "controls", "n", "rho", "perm_p"], pt)

    gt = []
    for g in BINS:
        xs = [r for r in rows if cbin(r["clones"]) == g]
        fr = [r["frac"] for r in xs]
        gt.append([g, len(xs), f"{statistics.median(fr):.3f}", f"{tx.q(fr, .1):.3f}", f"{tx.q(fr, .9):.3f}",
                   f"{statistics.median(r['clonal_n'] for r in xs):.0f}", f"{statistics.median(r['tot'] for r in xs):.0f}"])
    tx.write(out / "pooled_by_clones.tsv", ["clones", "n_sample_pipeline", "median_clonal_frac", "p10", "p90",
                                             "median_clonal_n", "median_total_snvs"], gt)

    wt = []
    for lab, sub, mp in [("all_pipelines", rows, 10),
                         ("MuTect_only", [r for r in rows if r["caller"] == "MuTect"], 5),
                         ("SomaticSniper_only", [r for r in rows if r["caller"] == "SomaticSniper"], 5)]:
        for y in ("frac", "clonal_n"):
            ns, n, rho, p, neg, tested = within(sub, y, mp)
            wt.append([lab, y, mp, ns, n, f"{rho:.3f}", f"{p:.4f}", f"{neg}/{tested}"])
    tx.write(out / "within_sample.tsv", ["pipelines", "y", "min_pipelines", "n_samples", "n_rows",
                                          "pooled_within_rho", "perm_p", "samples_with_negative_rho"], wt)

    ph = []
    r2 = [r for r in rows if r["clones"] >= 2]
    for lab, sub, mp in [("all_pipelines_clones>=2", r2, 5),
                         ("MuTect_only_clones>=2", [r for r in r2 if r["caller"] == "MuTect"], 3)]:
        for y in ("frac", "clonal_n"):
            ns, n, rho, p, neg, tested = within(sub, y, mp)
            ph.append([lab, y, mp, ns, n, f"{rho:.3f}", f"{p:.4f}", f"{neg}/{tested}"])
    tx.write(out / "within_sample_posthoc_excl_monoclonal.tsv", ["pipelines", "y", "min_pipelines", "n_samples", "n_rows",
                                                               "pooled_within_rho", "perm_p", "samples_with_negative_rho"], ph)

    by = defaultdict(list)
    for r in rows:
        by[r["sample"]].append(r)
    means = [{"clones": statistics.fmean(x["clones"] for x in g), "frac": statistics.fmean(x["frac"] for x in g)}
             for g in by.values() if len(g) >= 10]
    bt = []
    tx.corr_row("between_sample_means", means, "clones", "frac", bt)
    tx.write(out / "between_sample.tsv", ["subset", "x", "y", "controls", "n", "rho", "perm_p"], bt)

    svg(rows, out / "within_sample_deviation.svg")
    print(f"rows used: {len(rows)}; samples: {len(by)}")


if __name__ == "__main__":
    main()
