#!/usr/bin/env python3
"""PRCGAP (Sakamoto 2026): does a haplotype with more tumor read depth carry more somatic SNVs?

Usage: python3 tools/prcgap_snv_vs_hap_depth.py <extracted_dir> <out_dir>

Two views, autosomes only, with the strict SNV filter of prcgap_hap_snv_ratio.py.
1. Bin view: every 50 kb bin of either haplotype, grouped by tumor depth decile; SNVs per Mb in each group.
   Different regions differ in mutation rate, so this view is confounded by region.
2. Paired view: in each 20 Mb CHM13 window, compare hap1 with hap2 at the same place. Fit on all windows, and again on
   windows whose depth ratio is within 2x, because windows where one haplotype is nearly lost dominate the first fit.
   Model: hap1 share of SNVs = logistic(b * log2(depth1 / depth2)), with the retained-length ratio as offset.
   b = 1 means the SNV count is proportional to depth; b = 0 means depth does not matter.
Depth means tumor_depth / 50 kb from {sample}.hap{1,2}.copynumber.txt. Higher depth raises both copy number and calling power;
this script does not separate the two.
"""
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prcgap_hap_snv_ratio import BIN, SAMPLES, WINDOW, index_of, load_sample, strict_filter, tsv  # noqa: E402

matplotlib.rcParams["font.family"] = "Noto Sans CJK JP"
AUTOS = {f"chr{i}" for i in range(1, 23)}
MIN_WINDOW_SNV = 10
MIN_WINDOW_FRACTION = .5  # each haplotype needs depth bins over half of the window
INK, MUTE, LINE = "#1c2a26", "#5a6a62", "#d4dcd6"


def logistic_fit(x, k, n, offset):
    """Binomial GLM with logit link, k of n successes, logit p = a + b x + offset; Newton steps. Returns a, b, se_b."""
    X = np.column_stack([np.ones_like(x), x])
    beta = np.zeros(2)
    for _ in range(50):
        eta = X @ beta + offset
        p = 1 / (1 + np.exp(-eta))
        w = n * p * (1 - p)
        grad = X.T @ (k - n * p)
        hess = X.T @ (X * w[:, None])
        step = np.linalg.solve(hess, grad)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    cov = np.linalg.inv(hess)
    return beta[0], beta[1], math.sqrt(cov[1, 1])


def bin_depths(root, s):
    """{(contig, index rounded): tumor mean depth, normal mean depth} for both haplotypes."""
    out = {}
    for h in ("hap1", "hap2"):
        for row in tsv(root / s / "copynumber" / f"{s}.{h}.copynumber.txt"):
            if row["chrom"] in AUTOS:
                out[(row["contig"], round(float(row["index"]), 4))] = (float(row["tumor_depth"]) / BIN, float(row["normal_depth"]) / BIN)
    return out


def chm13_window(placement, contig, pos):
    for p in placement.get(contig, []):
        if p["cs"] <= pos < p["ce"]:
            frac = (pos - p["cs"]) / max(p["ce"] - p["cs"], 1)
            ref = p["rs"] + frac * (p["re"] - p["rs"]) if p["strand"] == "+" else p["re"] - frac * (p["re"] - p["rs"])
            return p["chrom"], int(ref // WINDOW)
    return None


def main():
    root, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    decile_rows, window_rows, summary = [], [], []
    for s in SAMPLES:
        contigs, _, placement = load_sample(root, s)
        depth = bin_depths(root, s)
        snv_in_bin = defaultdict(int)
        unmatched = 0
        for r in tsv(root / s / "point_mutation" / f"{s}.deepsomatic.snv.annotated_checked_gnomad.txt"):
            info = contigs.get(r["Contig"])
            if not strict_filter(r) or info is None or info["chrom"] not in AUTOS or info["hap"] != "hap" + r["Haplotype"][-1]:
                continue
            key = (r["Contig"], round(index_of(info, placement, r["Contig"], int(r["Start"])), 4))
            if key in depth:
                snv_in_bin[key] += 1
            else:
                unmatched += 1

        # 1. bin view
        keys = [k for k, (t, nd) in depth.items() if nd > 0]
        tumor = np.array([depth[k][0] for k in keys])
        count = np.array([snv_in_bin.get(k, 0) for k in keys])
        rank = np.argsort(np.argsort(tumor, kind="stable"), kind="stable")  # rank groups, because many bins tie at depth 0
        group = rank * 10 // len(tumor)
        for g in range(10):
            m = group == g
            decile_rows.append(dict(sample=s, decile=g + 1, depth_low=round(float(tumor[m].min()), 1), depth_high=round(float(tumor[m].max()), 1), median_depth=round(float(np.median(tumor[m])), 1),
                                    bins=int(m.sum()), snv=int(count[m].sum()), snv_per_mb=round(count[m].sum() / (m.sum() * BIN / 1e6), 3)))
        rho = float(np.corrcoef(rank, count)[0, 1])  # rank vs raw count, a rough monotonic measure

        # 2. paired view: per-window mean depth and SNV count, per haplotype
        acc = defaultdict(lambda: {"hap1": [0, 0.0, 0], "hap2": [0, 0.0, 0]})  # bins, depth sum, snv
        for contig, info in contigs.items():
            if info["chrom"] not in AUTOS or contig not in placement:
                continue
            for b in range(info["n"]):
                key = (contig, round(index_of(info, placement, contig, b * BIN), 4))
                if key not in depth or depth[key][1] <= 0:
                    continue
                w = chm13_window(placement, contig, b * BIN)
                if w is None or w[0] != info["chrom"]:
                    continue
                a = acc[w][info["hap"]]
                a[0] += 1
                a[1] += depth[key][0]
                a[2] += snv_in_bin.get(key, 0)
        full = WINDOW / BIN
        xs, ks, ns, offs = [], [], [], []
        for w, d in sorted(acc.items()):
            b1, b2 = d["hap1"][0], d["hap2"][0]
            k1, k2 = d["hap1"][2], d["hap2"][2]
            if b1 / full < MIN_WINDOW_FRACTION or b2 / full < MIN_WINDOW_FRACTION or k1 + k2 < MIN_WINDOW_SNV:
                continue
            m1, m2 = d["hap1"][1] / b1, d["hap2"][1] / b2
            if m1 <= 0 or m2 <= 0:
                continue
            x = math.log2(m1 / m2)
            xs.append(x), ks.append(k1), ns.append(k1 + k2), offs.append(math.log(b1 / b2))
            window_rows.append(dict(sample=s, chrom=w[0], start_mb=w[1] * 20, hap1_depth=round(m1, 1), hap2_depth=round(m2, 1), hap1_bins=b1, hap2_bins=b2,
                                    hap1_snv=k1, hap2_snv=k2, log2_depth_ratio=round(x, 3), log2_snv_rate_ratio=round(math.log2((k1 + .5) / b1 / ((k2 + .5) / b2)), 3)))
        x, k, n, o = map(np.array, (xs, ks, ns, offs))
        a, b, se = logistic_fit(x, k, n, o)
        near = np.abs(x) <= 1  # both haplotypes present, depth within 2x; excludes LOH-like windows
        a2, b2_, se2 = logistic_fit(x[near], k[near], n[near], o[near])
        big = np.abs(x) >= math.log2(1.3)
        summary.append(dict(sample=s, autosome_bins=len(keys), snv_used=int(count.sum()), snv_unmatched=unmatched,
                            decile1_snv_per_mb=decile_rows[-10]["snv_per_mb"], decile10_snv_per_mb=decile_rows[-1]["snv_per_mb"],
                            decile10_over_1=round(decile_rows[-1]["snv_per_mb"] / max(decile_rows[-10]["snv_per_mb"], 1e-9), 2),
                            bin_spearman=round(rho, 3), paired_windows=len(xs), windows_depth_gap_ge_1_3x=int(big.sum()),
                            paired_slope=round(b, 3), slope_ci_low=round(b - 1.96 * se, 3), slope_ci_high=round(b + 1.96 * se, 3),
                            windows_within_2x=int(near.sum()), within_2x_slope=round(b2_, 3), within_2x_ci_low=round(b2_ - 1.96 * se2, 3), within_2x_ci_high=round(b2_ + 1.96 * se2, 3)))
        print(summary[-1])

    for name, data in (("summary.tsv", summary), ("per_decile.tsv", decile_rows), ("per_window_pair.tsv", window_rows)):
        with open(out / name, "w", newline="") as f:
            w = csv.DictWriter(f, data[0].keys(), delimiter="\t")
            w.writeheader()
            w.writerows(data)
    plot(decile_rows, window_rows, summary, out)


def plot(deciles, windows, summary, out):
    fig, axes = plt.subplots(2, 8, figsize=(17, 5.4), dpi=150)
    hue = "#1f6f8b"
    slope = {r["sample"]: r for r in summary}
    for j, s in enumerate(SAMPLES):
        ax = axes[0, j]
        d = [r for r in deciles if r["sample"] == s]
        ax.plot([r["median_depth"] for r in d], [r["snv_per_mb"] for r in d], "o-", color=hue, ms=3.5, lw=1.2)
        ax.set_title(s, fontsize=10, color=INK)
        ax.set_ylim(bottom=0)
        ax.tick_params(labelsize=7, colors=MUTE, length=0)
        if j == 0:
            ax.set_ylabel("每 Mb SNV 數", fontsize=9, color=INK)
        ax.set_xlabel("該 bin tumor depth（×）", fontsize=7.5, color=MUTE)
        ax = axes[1, j]
        w = [r for r in windows if r["sample"] == s]
        ax.scatter([r["log2_depth_ratio"] for r in w], [r["log2_snv_rate_ratio"] for r in w], s=9, color=hue, alpha=.6, lw=0)
        lim = 2.5
        g = np.linspace(-lim, lim, 2)
        ax.plot(g, g, color=MUTE, lw=.8, ls="--")
        ax.axhline(0, color=LINE, lw=.6)
        ax.axvline(0, color=LINE, lw=.6)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        r = slope[s]
        ax.axvspan(-1, 1, color="#f3efe4", zorder=0)
        ax.text(.04, .96, f"全部 {r['paired_slope']:.2f}\n2 倍內 {r['within_2x_slope']:.2f}", transform=ax.transAxes, va="top", fontsize=7.5, color=INK)
        ax.tick_params(labelsize=7, colors=MUTE, length=0)
        ax.set_xlabel("log2 depth hap1/hap2", fontsize=7.5, color=MUTE)
        if j == 0:
            ax.set_ylabel("log2 SNV 密度 hap1/hap2", fontsize=9, color=INK)
        for a in axes[:, j]:
            for sp in ("top", "right"):
                a.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                a.spines[sp].set_color(LINE)
    fig.suptitle("上：50 kb bin 依 depth 分 10 組；下：同一 20 Mb 區段兩條 haplotype 相比（虛線＝SNV 和 depth 成正比；淺色帶＝depth 差 2 倍內）", fontsize=10.5, color=INK)
    fig.tight_layout()
    fig.savefig(out / "snv_vs_hap_depth.png")


if __name__ == "__main__":
    main()
