"""Figure for colo829_hp_depth_snv.py: SNV density vs per-haplotype depth.

Usage: python3 tools/plot_colo829_hp_depth_snv.py <out_dir>
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["font.family"] = "Noto Sans CJK JP"
INK, MUTE, GRID = "#1a1a19", "#6b6a63", "#e4e3de"
HAP = {"haplotype1": ("#2a78d6", "o", "HP1"), "haplotype2": ("#eb6834", "s", "HP2")}

out = Path(sys.argv[1])
runs = list(csv.DictReader(open(out / "cn_runs.tsv"), delimiter="\t"))
pairs = list(csv.DictReader(open(out / "pairs_depth.tsv"), delimiter="\t"))
bycn = {r["cn"]: r for r in csv.DictReader(open(out / "density_by_cn.tsv"), delimiter="\t") if r["hap"] == "both"}

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw={"width_ratios": [1.35, 1]})

# A: each run of constant CN on one haplotype
base = float(bycn["CN1"]["density"]) / float(bycn["CN1"]["median_dp"])
for hap, (col, mk, lab) in HAP.items():
    rs = [r for r in runs if r["hap"] == hap]
    a.scatter([float(r["median_dp"]) for r in rs], [float(r["density"]) for r in rs],
              s=[max(12, float(r["span_mb"]) * 1.2) for r in rs], c=col, marker=mk, alpha=0.75,
              edgecolors="white", linewidths=1.2, label=lab, zorder=3)
xs = [40, 260]
a.plot(xs, [base * x for x in xs], ls="--", color=MUTE, lw=1.5, zorder=2)
a.text(250, base * 250 + 1.5, "若密度和深度成正比", color=MUTE, ha="right", fontsize=9)
g = 44618 / sum(float(r["span_mb"]) for r in runs)
a.axhline(g, color=INK, lw=1, zorder=1)
a.text(175, g - 2.3, f"全基因組平均 {g:.1f} 個／Mb", color=INK, ha="center", fontsize=9)
for cn in ("CN1", "CN2", "CN4"):
    r = bycn[cn]
    a.annotate(f"{cn}：{float(r['density']):.1f}", (float(r["median_dp"]), float(r["density"])),
               xytext=(0, -26), textcoords="offset points", ha="center", fontsize=9, color=INK)
a.set_ylim(0, 45)
a.set_xlabel("該 HP 的深度（SNV 位點 DP 中位數）", color=INK)
a.set_ylabel("該 HP 每 Mb 的 SNV 數", color=INK)
a.set_title("A. 每段（同一條 HP、同一個 CN）的深度與 SNV 密度\n點的大小＝片段長度；超出 45 的 3 段（chr1 約 128–144 Mb）未畫", fontsize=10.5, loc="left", color=INK)
a.legend(frameon=False, loc="upper left", markerscale=0.6)

# B: homolog pairs
pp = [p for p in pairs if p["one_side_empty"] == "False"]
b.plot([0.25, 0.75], [0.25, 0.75], ls="--", color=MUTE, lw=1.5)
b.axhline(0.5, color=INK, lw=1)
b.text(0.745, 0.71, "成正比", color=MUTE, ha="right", fontsize=9)
b.text(0.26, 0.508, "與深度無關", color=INK, fontsize=9)
for p in pp:
    x, y = float(p["depth_share_hap1"]), float(p["density_share_hap1"])
    odd = p["pair"] in ("chr14", "chr16")
    b.scatter(x, y, s=60, c="white" if odd else "#2a78d6", edgecolors="#2a78d6", linewidths=1.5, zorder=3)
    if abs(x - 0.5) > 0.1 or odd:
        b.annotate(p["pair"].replace("len", "").replace("Mb", " Mb"), (x, y), xytext=(6, -13 if x < 0.4 else 4), textcoords="offset points", fontsize=8.5, color=INK)
b.set_xlim(0.25, 0.75)
b.set_ylim(0.25, 0.75)
b.set_xlabel("HP1 的深度占比（HP1 ÷ 兩條）", color=INK)
b.set_ylabel("HP1 的 SNV 密度占比", color=INK)
b.set_title("B. 兩條都在的 11 對同源染色體\n空心＝配對長度不可靠（chr14、chr16）", fontsize=10.5, loc="left", color=INK)

for ax in (a, b):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=MUTE)
fig.tight_layout()
fig.savefig(out / "depth_vs_density.png", dpi=150)
