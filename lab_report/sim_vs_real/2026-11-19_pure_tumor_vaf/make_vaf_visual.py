#!/usr/bin/env python3
"""Plain VAF picture: HG008 ONT (pure tumour, 1+1) and three diplosim trees coloured by clone (2026-11-19).

Usage: python3 make_vaf_visual.py SIM_DIR OUT_PNG
SIM_DIR holds c54_s1..200 (see make_vaf.py). The three trees are the 10th, 50th and 90th percentile of
"share of SNVs with VAF < 0.2" among the 200 runs. Same detection filter as make_vaf.py (alt >= 3, VAF >= 0.07).
"""
import csv, sys, collections
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]
REAL = "#C2410C"
CLONE_COLORS = ["#1D4ED8", "#0F766E", "#A21CAF", "#CA8A04"]
BINS = [i / 40 for i in range(41)]

def keep(a, n): return n and a >= 3 and a / n >= 0.07

def load_sim(d):
    rows = []
    for x in csv.DictReader(open(d / "diplosim.tsv"), delimiter="\t"):
        a, n = int(x["VAR_COUNT"]), int(x["DEPTH"])
        if keep(a, n):
            rows.append((a / n, x["CLUSTER"], float(x["TRUE_CCF"])))
    return rows

sim_dir = Path(sys.argv[1])
runs = []
for s in range(1, 201):
    d = sim_dir / f"c54_s{s}"
    if (d / "diplosim.tsv").exists():
        r = load_sim(d)
        runs.append((sum(v < 0.2 for v, _, _ in r) / len(r), s, r))
runs.sort()
picks = [runs[int(q * (len(runs) - 1))] for q in (0.1, 0.5, 0.9)]

real = [int(x["alt_counts"]) / (int(x["alt_counts"]) + int(x["ref_counts"]))
        for x in csv.DictReader(open("/bip8_disk/boyu114/hg008_haploclone/input/data.tsv"), delimiter="\t")]

fig = plt.figure(figsize=(18, 11), dpi=140)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.5, wspace=0.18, left=0.05, right=0.985, top=0.86, bottom=0.095)
fig.suptitle("純腫瘤的 VAF 分布：每個 clone 是一個峰，峰的位置 ≈ CCF ÷ 2", fontsize=23, weight="bold", x=0.05, ha="left")
fig.text(0.05, 0.905, "1+1 區、purity 1：帶突變的細胞比例（CCF）× 1 份 ÷ 2 份 → VAF ≈ CCF ÷ 2。truncal（所有癌細胞都有）在 0.5，越小的 clone 越靠左。",
         fontsize=13.5, color="#374151")

ax = fig.add_subplot(gs[0, :])
ax.hist(real, bins=BINS, color=REAL, alpha=0.85, edgecolor="white")
ax.set_xlim(0, 1); ax.tick_params(labelsize=12)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_ylabel("SNV 數", fontsize=13); ax.set_xlabel("VAF", fontsize=13)
top = max(ax.get_ylim())
ax.annotate("主峰 ≈ 0.5\n大多數 SNV 是 truncal", xy=(0.49, top * 0.9), xytext=(0.66, top * 0.82), fontsize=14, color=REAL,
            arrowprops=dict(arrowstyle="->", color=REAL, lw=1.8))
ax.annotate(f"VAF < 0.2 只有 {sum(v < 0.2 for v in real) / len(real):.1%}\n（subclone 的 SNV 很少）", xy=(0.15, top * 0.06), xytext=(0.03, top * 0.45),
            fontsize=13, color="#374151", arrowprops=dict(arrowstyle="->", color="#6B7280", lw=1.5))
ax.annotate(f"VAF ≥ 0.9：{sum(v >= 0.9 for v in real)} 個\ndiplosim 產生不出", xy=(0.97, top * 0.02), xytext=(0.82, top * 0.4),
            fontsize=12.5, color="#374151", arrowprops=dict(arrowstyle="->", color="#6B7280", lw=1.5))
ax.set_title(f"① 真實 HG008 ONT 54×（1+1 區、purity ≈ 1、ClairS PASS {len(real):,} 個 SNV）：不知道每個 SNV 來自哪個 clone，只有一個顏色",
             fontsize=14.5, loc="left", weight="bold")

labels = ["低 VAF 少（第 10 百分位）", "中間（第 50 百分位）", "低 VAF 多（第 90 百分位）"]
for j, ((frac, seed, rows), lab) in enumerate(zip(picks, labels)):
    ax = fig.add_subplot(gs[1, j])
    by = collections.defaultdict(list); ccf = {}
    for v, c, f in rows:
        by[c].append(v); ccf[c] = f
    order = sorted(by, key=lambda c: -ccf[c])
    ax.hist([by[c] for c in order], bins=BINS, stacked=True, color=CLONE_COLORS[:len(order)], edgecolor="white",
            label=[f"clone {c}：CCF {ccf[c]:.2f}，{len(by[c]):,} 個 SNV" for c in order])
    for k, c in enumerate(order):
        ax.axvline(ccf[c] / 2, color=CLONE_COLORS[k], ls="--", lw=1.4)
    ax.set_xlim(0, 1); ax.tick_params(labelsize=11)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_xlabel("VAF（虛線 = CCF ÷ 2）", fontsize=12.5)
    if j == 0: ax.set_ylabel("SNV 數", fontsize=13)
    ax.legend(fontsize=10.5, frameon=False, loc="upper left")
    ax.set_title(f"{'②③④'[j]} diplosim seed {seed}：{lab}\nVAF < 0.2 占 {frac:.1%}", fontsize=13.5, loc="left", weight="bold")

fig.text(0.05, 0.012, "diplosim：3 群、5,000 個 SNV、深度 54、purity 1.0；模擬 SNV 套用和真實相同的偵測門檻（alt ≥ 3、VAF ≥ 0.07）。②③④ 從 200 棵樹中挑出。HG008 落在 200 棵的第 28 百分位（VAF < 0.2 的比例）。",
         fontsize=10.5, color="#6B7280")
fig.savefig(sys.argv[2])
print("picked seeds", [(s, round(f, 3)) for f, s, _ in picks])
