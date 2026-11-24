#!/usr/bin/env python3
"""Plot tools/hg008_snv_hap_inheritance.py output. Usage: python3 tools/plot_hg008_snv_hap_inheritance.py TABLE_DIR OUT_PNG"""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

T, OUT = sys.argv[1:3]
for f in font_manager.findSystemFonts():
    if "NotoSansCJK" in f or "NotoSansTC" in f:
        font_manager.fontManager.addfont(f)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=f).get_name()
        break
s = {(r["group"], r["filter"]): r for r in csv.DictReader(open(f"{T}/summary.tsv"), delimiter="\t")}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
labels, obs, ch, ns = [], [], [], []
for g, name in (("truncal", "main clone SNV"), ("branch", "分支 SNV")):
    r = s[(g, "all")]
    labels.append(name)
    obs.append(100 * float(r["consistent_frac"]))
    ch.append(100 * float(r["chance_frac"]))
    ns.append(f'{r["consistent"]}／{r["k_ge2"]} 個')
x = range(len(labels))
ax[0].bar([i - 0.2 for i in x], obs, 0.4, color="#2C5F9E", label="實測：各株 HP 都相同")
ax[0].bar([i + 0.2 for i in x], ch, 0.4, color="#9AA3AE", label="各株互不相關時的隨機值")
for i in x:
    ax[0].text(i - 0.2, obs[i] + 1, f"{obs[i]:.1f}%\n{ns[i]}", ha="center", fontsize=9)
    ax[0].text(i + 0.2, ch[i] + 1, f"{ch[i]:.1f}%", ha="center", fontsize=9)
ax[0].set_xticks(list(x), labels)
ax[0].set_ylim(0, 118)
ax[0].set_ylabel("SNV 比例（%；分母＝≥ 2 株定出 HP 的 SNV）")
ax[0].set_title("① 8 株 clone（PacBio 定相）：同一個 SNV 在各株是否同一條 HP")
ax[0].legend(fontsize=8, loc="center right")
rates = [float(r["detection_rate"]) for r in csv.DictReader(open(f"{T}/sc_truncal_1p1.tsv"), delimiter="\t")]
ax[1].hist(rates, bins=[i / 50 for i in range(0, 51)], color="#2EA57F")
ax[1].set_xlim(0, 1)
ax[1].set_xlabel("每顆細胞查到的 main clone SNV 比例（1+1 區）")
ax[1].set_ylabel("細胞數（共 119 顆）")
ax[1].set_title("② 119 顆單細胞（short read，未定相）：是否都帶 main clone SNV")
fig.tight_layout()
fig.savefig(OUT, dpi=150)
