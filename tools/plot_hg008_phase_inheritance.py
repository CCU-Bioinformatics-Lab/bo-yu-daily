#!/usr/bin/env python3
"""Figure for lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance: do pairs of truncal SNVs keep the same
cis/trans relation in all HG008 clones? Reads the tables of tools/hg008_phase_inheritance.py.

Usage: python3 tools/plot_hg008_phase_inheritance.py TABLE_DIR OUT_PNG
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib import font_manager

TAB, OUT = Path(sys.argv[1]), Path(sys.argv[2])
for fam in ("Noto Sans CJK TC", "Noto Sans CJK JP", "Droid Sans Fallback"):
    if any(f.name == fam for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = fam
        break
plt.rcParams["axes.unicode_minus"] = False


def rows(name):
    with open(TAB / name) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["group"] == "truncal"]


OKC, BADC, INK = "#2C5F9E", "#D23A2E", "#18222F"
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw={"width_ratios": [1.25, 0.8, 1.1]})
summ = rows("summary.tsv")[0]
chance = float(summ["chance_frac"]) * 100


def bars(a, labels, recs, title):
    fr = [float(r["consistent_frac"]) * 100 for r in recs]
    b = a.bar(labels, fr, color=OKC, width=0.62)
    for rect, r, f in zip(b, recs, fr):
        a.text(rect.get_x() + rect.get_width() / 2, f + 1.5, f"{f:.1f}%", ha="center", va="bottom",
               fontsize=12, fontweight="bold", color=INK)
        a.text(rect.get_x() + rect.get_width() / 2, f / 2, f"{r['consistent']}\n／ {r['comparable_pairs']} 對",
               ha="center", va="center", fontsize=10, color="white", linespacing=1.4)
    a.axhline(chance, color=BADC, ls="--", lw=1.4)
    a.text(len(labels) - 0.55, chance + 2.5, f"虛線：各株互不相關時的隨機值，約 {chance:.0f}%", ha="right", va="bottom",
           fontsize=9.5, color=BADC, bbox=dict(facecolor="white", edgecolor="none", pad=2.5))
    a.set_ylim(0, 112)
    a.set_yticks(range(0, 101, 20))
    a.set_ylabel("各株答案一致的配對比例（%）")
    a.set_title(title, fontsize=12, loc="left")
    a.spines[["top", "right"]].set_visible(False)


dist = rows("by_distance.tsv")
bars(ax[0], [r["distance"].replace("<1 kb", "< 1 kb").replace(">=100 kb", "≥ 100 kb") for r in dist], dist,
     "① 依兩個 SNV 的距離")
ax[0].set_xlabel("同一對主幹 SNV 之間的距離")
loh = rows("by_loh.tsv")
bars(ax[1], ["兩條都在", "有一株\n只剩一條（LOH）"], loh, "② 依該區段的拷貝數")
ax[1].set_xlabel("配對所在區段")

mino = rows("minority.tsv")
single = {r["minority_clones"]: int(r["discordant_pairs"]) for r in mino if r["n_minority_clones"] == "1"}
clones = sorted(single, key=single.get)
ax[2].barh(clones, [single[c] for c in clones], color=BADC, height=0.62)
for i, c in enumerate(clones):
    ax[2].text(single[c] + 0.4, i, str(single[c]), va="center", fontsize=10, color=INK)
n_single = sum(single.values())
n_multi = sum(int(r["discordant_pairs"]) for r in mino if r["n_minority_clones"] in ("2", "3"))
n_tie = sum(int(r["discordant_pairs"]) for r in mino if r["minority_clones"] == "tie")
ax[2].set_title(f"③ 不一致的 {int(summ['discordant'])} 對：是哪一株和別人不同", fontsize=12, loc="left")
ax[2].set_xlabel(f"只有這一株不同的配對數（共 {n_single} 對；另有 2–3 株不同 {n_multi} 對、票數相同 {n_tie} 對）")
ax[2].spines[["top", "right"]].set_visible(False)
ax[2].set_xlim(0, max(single.values()) * 1.18)
ax[2].xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5))

fig.suptitle(f"HG008 的 8 株 clone：{summ['comparable_pairs']} 對主幹 SNV 中，{summ['consistent']} 對"
             f"（{float(summ['consistent_frac']) * 100:.1f}%）在每一株都是同一種關係（同一條或不同條染色體）",
             fontsize=13.5, x=0.01, ha="left", fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(OUT, dpi=150)
print(OUT)
