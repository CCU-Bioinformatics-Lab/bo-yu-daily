#!/usr/bin/env python3
"""HG008 ONT (1+1 regions) vs diplosim at matched settings: HP split and count features (2026-11-19).

Usage: python3 make_figure.py REAL_DATA_HP SIM_DIR OUT_PNG
  REAL_DATA_HP  /bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv
  SIM_DIR       holds in1..in5/data_hp.tsv (diplosim --n-clones 3 --n-snv 5816 --coverage 54
                --min-tumour-purity 1 --max-tumour-purity 1 --seed 1..5, then tools/diplosim_to_haploclone.py)
Prints the numbers shown in the figure.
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

REAL_C, SIM_C, HP1_C, HP2_C, NA_C = "#C2410C", "#2563EB", "#0F766E", "#7C3AED", "#BFC5CC"

def load(p):
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    I = int
    out = dict(hp1=0, hp2=0, na=0, depth=[], share=[], tagged=0, total=0)
    for x in rows:
        out[{"HP1": "hp1", "HP2": "hp2"}.get(x["snv_hp"], "na")] += 1
        d = I(x["ref_counts"]) + I(x["alt_counts"])
        a = I(x["ref_hp1"]) + I(x["alt_hp1"]); b = I(x["ref_hp2"]) + I(x["alt_hp2"])
        out["depth"].append(d); out["tagged"] += a + b; out["total"] += d
        if a + b >= 10:
            out["share"].append(a / (a + b))
    return out

real = load(sys.argv[1])
sims = [load(Path(sys.argv[2]) / f"in{s}" / "data_hp.tsv") for s in range(1, 6)]
out = sys.argv[3]

def vmr(v): return st.pvariance(v) / st.mean(v)
print("real", real["hp1"], real["hp2"], real["na"], "tagged", round(real["tagged"] / real["total"], 3), "VMR", round(vmr(real["depth"]), 2))
for i, s in enumerate(sims, 1):
    print("sim", i, s["hp1"], s["hp2"], s["na"], "tagged", round(s["tagged"] / s["total"], 3), "VMR", round(vmr(s["depth"]), 2))

fig = plt.figure(figsize=(16, 9), dpi=150)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.25], hspace=0.55, wspace=0.3, left=0.15, right=0.97, top=0.88, bottom=0.09)
fig.suptitle("1+1 區的 SNV：真實 HG008 對 diplosim（深度 54、purity 1.0、5,816 個 SNV）", fontsize=20, weight="bold", x=0.02, ha="left")

# Row 1: HP split of SNVs
ax = fig.add_subplot(gs[0, :])
bars = [("真實 HG008 ONT", real["hp1"], real["hp2"], real["na"])]
m = lambda k: st.mean(s[k] for s in sims)
bars.append(("diplosim（5 棵樹平均）", m("hp1"), m("hp2"), m("na")))
for y, (lab, a, b, c) in enumerate(bars[::-1]):
    n = a + b + c
    ax.barh(y, a / n, color=HP1_C, height=0.6)
    ax.barh(y, b / n, left=a / n, color=HP2_C, height=0.6)
    ax.barh(y, c / n, left=(a + b) / n, color=NA_C, height=0.6)
    ax.text(a / n / 2, y, f"HP1 {a:,.0f}", color="white", ha="center", va="center", fontsize=14, weight="bold")
    ax.text(a / n + b / n / 2, y, f"HP2 {b:,.0f}", color="white", ha="center", va="center", fontsize=14, weight="bold")
    if c / n > 0.05:
        ax.text((a + b) / n + c / n / 2, y, f"判不出 {c:,.0f}", ha="center", va="center", fontsize=13)
ax.set_yticks([0, 1]); ax.set_yticklabels([b[0] for b in bars[::-1]], fontsize=14)
ax.set_xlim(0, 1); ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=12)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("① SNV 落在哪條 HP：真實與模擬都是 HP1、HP2 約各半（判得出的 SNV 中，HP2 占 0.500）", fontsize=15, loc="left")

def tidy(ax):
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=12)

# Row 2a: tagged read fraction
ax = fig.add_subplot(gs[1, 0]); tidy(ax)
vals = [real["tagged"] / real["total"], st.mean(s["tagged"] / s["total"] for s in sims)]
ax.bar([0, 1], vals, color=[REAL_C, SIM_C], width=0.6)
for x, v in enumerate(vals): ax.text(x, v + 0.02, f"{v:.0%}", ha="center", fontsize=16, weight="bold")
ax.set_xticks([0, 1]); ax.set_xticklabels(["真實", "diplosim"], fontsize=14)
ax.set_ylim(0, 1.15); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0%", "50%", "100%"])
ax.set_title("② 有 HP 標籤的 read 比例\n模擬每條 read 都有標籤", fontsize=14, loc="left")

# Row 2b: depth distribution
ax = fig.add_subplot(gs[1, 1]); tidy(ax)
bins = range(0, 131, 4)
ax.hist(sims[1]["depth"], bins=bins, color=SIM_C, alpha=0.55, label=f"diplosim（VMR {vmr(sims[1]['depth']):.2f}）")
ax.hist(real["depth"], bins=bins, histtype="step", color=REAL_C, lw=2.5, label=f"真實（VMR {vmr(real['depth']):.2f}）")
ax.set_xlabel("每個 SNV 的深度（read 數）", fontsize=13); ax.set_ylabel("SNV 數", fontsize=13)
ax.legend(fontsize=12, frameon=False)
ax.set_title("③ 深度分布：中位數都是 54\n真實起伏大很多", fontsize=14, loc="left")

# Row 2c: per-site HP1 read share
ax = fig.add_subplot(gs[1, 2]); tidy(ax)
bins = [i / 40 for i in range(41)]
ax.hist(sims[1]["share"], bins=bins, color=SIM_C, alpha=0.55, density=True, label="diplosim")
ax.hist(real["share"], bins=bins, histtype="step", color=REAL_C, lw=2.5, density=True, label="真實")
ax.set_xlabel("每個 SNV 位點：HP1 read ÷（HP1＋HP2 read）", fontsize=13); ax.set_ylabel("密度", fontsize=13)
ax.legend(fontsize=12, frameon=False)
ax.set_title("④ 兩條 HP 的 read 分配：中心都在 0.5\n真實分得較散", fontsize=14, loc="left")

fig.text(0.02, 0.015, "真實：/bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv（ONT，NIST 1+1 區）。模擬：diplosim 3 群、seed 1–5；③④ 畫 seed 2。④ 只用 HP1＋HP2 ≥ 10 條 read 的位點。",
         fontsize=10, color="#555")
fig.savefig(out)
print("wrote", out)
