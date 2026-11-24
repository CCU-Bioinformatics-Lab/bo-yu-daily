#!/usr/bin/env python3
"""Pure-tumour VAF distribution: HG008 long read (1+1, purity ~1) vs 200 diplosim trees (2026-11-19).

Usage: python3 make_vaf.py SIM_DIR OUT_PNG
  SIM_DIR holds c54_s1..200 and c107_s1..200: diplosim --n-clones 3 --n-snv 5000 --coverage {54,107}
          --min-tumour-purity 1 --max-tumour-purity 1 --seed s
Simulated SNVs pass a detection filter only for this comparison (alt >= 3 and VAF >= 0.07, the floor
seen in the ONT ClairS PASS list); diplosim itself has no caller.
"""
import csv, sys, statistics as st
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]
SIM, REAL = "#2563EB", "#C2410C"
BINS = [i / 40 for i in range(41)]

def real_vaf(p):
    r = list(csv.DictReader(open(p), delimiter="\t"))
    return [int(x["alt_counts"]) / (int(x["alt_counts"]) + int(x["ref_counts"])) for x in r]

def sim_vaf(d):
    out = []
    for x in csv.DictReader(open(d / "diplosim.tsv"), delimiter="\t"):
        a, n = int(x["VAR_COUNT"]), int(x["DEPTH"])
        if n and a >= 3 and a / n >= 0.07:
            out.append(a / n)
    return out

def hist(v):
    c = [0] * 40
    for x in v:
        c[min(int(x * 40), 39)] += 1
    return [k / len(v) for k in c]

def stats(v):
    return {"中位數 VAF": st.median(v), "VAF < 0.2 的比例": sum(x < 0.2 for x in v) / len(v),
            "VAF 0.35–0.65 的比例": sum(0.35 <= x <= 0.65 for x in v) / len(v)}

def pct(x, arr):
    return 100 * sum(a < x for a in arr) / len(arr)

sim_dir = Path(sys.argv[1])
sets = [("ONT 54×（ClairS PASS，5,816 個）", real_vaf("/bip8_disk/boyu114/hg008_haploclone/input/data.tsv"), 54),
        ("PacBio 107×（4,995 個）", real_vaf("/bip8_disk/boyu114/hg008_haploclone_pacbio/input/data.tsv"), 107)]

fig, axes = plt.subplots(2, 4, figsize=(20, 10), dpi=130, gridspec_kw=dict(width_ratios=[2.2, 1, 1, 1]))
fig.patch.set_facecolor("white")
fig.subplots_adjust(left=0.05, right=0.985, top=0.86, bottom=0.08, hspace=0.6, wspace=0.32)
fig.suptitle("純腫瘤（purity ≈ 1、1+1 區）的 VAF 分布：HG008 long read 對 diplosim 200 棵樹", fontsize=21, weight="bold", x=0.05, ha="left")
fig.text(0.05, 0.905, "diplosim：3 群、purity 1.0、深度同真實；模擬 SNV 只在比較時套用偵測門檻（alt ≥ 3 且 VAF ≥ 0.07）。藍帶＝200 棵樹每格的 5–95% 範圍。",
         fontsize=12.5, color="#374151")
summary = []
for row, (lab, rv, cov) in enumerate(sets):
    sims = []
    for s in range(1, 201):
        d = sim_dir / f"c{cov}_s{s}"
        if (d / "diplosim.tsv").exists():
            sims.append(sim_vaf(d))
    H = [hist(v) for v in sims]
    lo = [sorted(h[i] for h in H)[int(0.05 * len(H))] for i in range(40)]
    hi = [sorted(h[i] for h in H)[int(0.95 * len(H)) - 1] for i in range(40)]
    med = [st.median(h[i] for h in H) for i in range(40)]
    rh = hist(rv)
    ax = axes[row, 0]
    xs = [b + 0.0125 for b in BINS[:-1]]
    ax.fill_between(xs, lo, hi, color=SIM, alpha=0.25, step="mid", label="diplosim 5–95%")
    ax.step(xs, med, where="mid", color=SIM, lw=1.5, label="diplosim 中位數")
    ax.step(xs, rh, where="mid", color=REAL, lw=2.6, label=f"HG008 {lab}")
    ax.set_xlim(0, 1); ax.set_xlabel("VAF", fontsize=13); ax.set_ylabel("SNV 比例（每格 0.025）", fontsize=12)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.legend(fontsize=11, frameon=False, loc="upper left"); ax.tick_params(labelsize=11)
    ax.set_title(f"{'①' if row == 0 else '⑤'} VAF 分布：{lab}", fontsize=14.5, loc="left", weight="bold")
    rs = stats(rv); ss = [stats(v) for v in sims]
    for j, key in enumerate(rs):
        ax = axes[row, j + 1]
        vals = [s[key] for s in ss]
        ax.hist(vals, bins=25, color=SIM, alpha=0.55)
        ax.axvline(rs[key], color=REAL, lw=3)
        p = pct(rs[key], vals)
        ax.set_title(f"{'②③④⑥⑦⑧'[row * 3 + j]} {key}\n真實 {rs[key]:.3f}，第 {p:.0f} 百分位", fontsize=13, loc="left")
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=10.5); ax.set_yticks([])
        summary.append((lab, key, rs[key], min(vals), st.median(vals), max(vals), p))
fig.text(0.05, 0.015, "真實：/bip8_disk/boyu114/hg008_haploclone/input/data.tsv、hg008_haploclone_pacbio/input/data.tsv。右側直方圖＝200 棵模擬樹的分布，橙線＝真實值。",
         fontsize=10.5, color="#6B7280")
fig.savefig(sys.argv[2])
print("set\tstatistic\treal\tsim_min\tsim_median\tsim_max\treal_percentile")
for r in summary:
    print("\t".join([r[0], r[1]] + [f"{x:.3f}" for x in r[2:6]] + [f"{r[6]:.0f}"]))
