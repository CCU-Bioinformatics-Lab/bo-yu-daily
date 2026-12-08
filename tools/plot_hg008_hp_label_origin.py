#!/usr/bin/env python3
"""Figure for 11-25 Q1: why HG008 8-clone HP agreement is 97.7% (oriented) and not raw-label agreement.

Left: one example -- same SNV, raw HiPhase labels differ between two clones, but after orienting each
phase block with GIAB-labelled anchors both land on the same assembly haplotype.
Right: on the same 3,232 main clone SNVs (>= 2 clones oriented), share where all clones agree:
raw GT vs oriented hap vs chance 0.5 ** (k - 1).

Usage: python3 tools/plot_hg008_hp_label_origin.py SNV_HAP_TSV OUT_PNG
"""
import collections
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch

for f in font_manager.findSystemFonts():
    if "NotoSansCJK" in f or "NotoSansTC" in f:
        font_manager.fontManager.addfont(f)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=f).get_name()
        break

SNV_HAP, OUT = sys.argv[1:3]

by = collections.defaultdict(list)
for r in csv.DictReader(open(SNV_HAP), delimiter="\t"):
    if r["group"] == "truncal" and r["hap"] != "NA":
        by[(r["chrom"], r["pos"])].append(r)
n = raw = ori = 0
chance = 0.0
for rs in by.values():
    if len(rs) < 2:
        continue
    n += 1
    raw += len({r["gt"] for r in rs}) == 1
    ori += len({r["hap"] for r in rs}) == 1
    chance += 0.5 ** (len(rs) - 1)
vals = [raw / n * 100, ori / n * 100, chance / n * 100]

HAP1, HAP2, TEST, GREY = "#2b6cb0", "#c05621", "#2f855a", "#4a5568"
fig = plt.figure(figsize=(14, 6.2))
ax = fig.add_axes([0.02, 0.05, 0.60, 0.85])
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")
ax.set_title("A（示意）同一個 SNV，兩株的原始編號不同，轉座標後相同", loc="left", fontsize=15, fontweight="bold")


def clone_row(y0, name, flip):
    ax.text(0.0, y0 + 0.75, name, fontsize=13, fontweight="bold", va="center")
    for j, lab in enumerate(("編號 0", "編號 1")):
        y = y0 + 1.3 - j * 1.1
        ax.plot([1.2, 5.6], [y, y], color=GREY, lw=2)
        ax.text(1.1, y, lab, ha="right", va="center", fontsize=10, color=GREY)
    line = 1 if flip else 0
    y = y0 + 1.3 - line * 1.1
    for x in (1.7, 2.5, 3.3, 4.9):
        ax.plot(x, y, "o", ms=13, color=HAP1)
    ax.plot(4.1, y, "*", ms=24, color=TEST)
    gt = "1|0" if flip else "0|1"
    ax.text(4.1, y0 - 0.6, f"被測 SNV 原始 GT = {gt}", ha="center", fontsize=11, color=TEST)
    ax.add_patch(FancyArrowPatch((5.8, y0 + 0.75), (6.9, y0 + 0.75), arrowstyle="-|>", mutation_scale=22, color=GREY, lw=2))
    ax.text(6.35, y0 + 1.15, "錨點多在編號 %d\n→ 編號 %d = hap1" % (line, line), ha="center", fontsize=9.5, color=GREY)
    ax.plot([7.1, 9.6], [y0 + 1.3, y0 + 1.3], color=HAP1, lw=3)
    ax.plot([7.1, 9.6], [y0 + 0.2, y0 + 0.2], color=HAP2, lw=3)
    ax.text(9.7, y0 + 1.3, "hap1", va="center", fontsize=11, color=HAP1)
    ax.text(9.7, y0 + 0.2, "hap2", va="center", fontsize=11, color=HAP2)
    ax.plot(8.35, y0 + 1.3, "*", ms=24, color=TEST)


clone_row(5.6, "株 2D6", flip=False)
clone_row(1.4, "株 SC9", flip=True)
ax.plot(1.7, 9.6, "o", ms=11, color=HAP1)
ax.text(1.95, 9.6, "錨點：同區塊其他 main clone SNV，GIAB 標 hap1", va="center", fontsize=10.5)
ax.plot(6.9, 9.6, "*", ms=18, color=TEST)
ax.text(7.15, 9.6, "被測 SNV（不當自己的錨點）", va="center", fontsize=10.5)
ax.text(3.4, 0.25, "HiPhase 每株、每區塊各自編號", ha="center", fontsize=11, color=GREY)
ax.text(8.35, 0.25, "GIAB 組裝座標（不是父源／母源）", ha="center", fontsize=11, color=GREY)

bx = fig.add_axes([0.70, 0.14, 0.28, 0.70])
labels = ["直接比\n原始 GT", "轉成 GIAB\nhap1／hap2 後比", "隨機基準"]
bars = bx.bar(labels, vals, color=["#a0aec0", TEST, "#e2e8f0"], edgecolor=GREY)
for b, v in zip(bars, vals):
    bx.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center", fontsize=13, fontweight="bold")
bx.set_ylim(0, 110)
bx.set_ylabel("所有帶它的株都同一個值（%）", fontsize=11)
bx.spines[["top", "right"]].set_visible(False)
bx.tick_params(axis="x", labelsize=10.5)
bx.set_title(f"B　同一批 {n:,} 個 main clone SNV\n（≥ 2 株轉得出座標）", loc="left", fontsize=14, fontweight="bold")
fig.savefig(OUT, dpi=150)
print(f"n={n} raw={vals[0]:.1f} oriented={vals[1]:.1f} chance={vals[2]:.1f} -> {OUT}")
