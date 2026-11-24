#!/usr/bin/env python3
"""diplosim assumptions vs literature vs HG008: one scorecard figure (2026-11-19).

Numbers are fixed here with their sources; marked 'unverified' where only a subagent read the paper.
Usage: python3 make_scorecard.py OUT_PNG
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]

SIM, REAL, LIT = "#2563EB", "#C2410C", "#6B7280"
STATUS = {"一致": "#15803D", "模擬偏乾淨": "#B45309", "不一致": "#B91C1C", "差不多（文獻未核對）": "#6B7280", "隨資料而變": "#7C3AED"}

fig, axes = plt.subplots(2, 4, figsize=(20, 13), dpi=130)
fig.patch.set_facecolor("white")
fig.subplots_adjust(left=0.04, right=0.985, top=0.80, bottom=0.14, hspace=1.05, wspace=0.35)
fig.suptitle("diplosim 的假設：文獻根據 × HG008 實測", fontsize=24, weight="bold", x=0.04, ha="left")
fig.text(0.04, 0.925, "每格一個假設。藍＝diplosim，橙＝HG008 實測，灰＝文獻（空心＝只有 subagent 讀過，未核對）。標題下方的色塊＝判斷。",
         fontsize=13, color="#374151")

def frame(ax, title, status, note):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_yticks([])
    ax.set_title(title, fontsize=15, loc="left", weight="bold", pad=40)
    ax.text(0.0, 1.05, f" {status} ", transform=ax.transAxes, ha="left", va="bottom", fontsize=12, color="white",
            weight="bold", bbox=dict(boxstyle="round,pad=0.3", fc=STATUS[status], ec="none"))
    ax.text(0, -0.2, note, transform=ax.transAxes, fontsize=10.5, color="#4B5563", va="top", wrap=True)

def dots(ax, items, xlim, fmt="{:.2f}"):
    """items: (label, value, color, hollow)"""
    ys = list(range(len(items)))[::-1]
    for y, (lab, v, c, hollow) in zip(ys, items):
        ax.hlines(y, xlim[0], v, color="#E5E7EB", lw=2, zorder=1)
        ax.scatter(v, y, s=170, color="white" if hollow else c, edgecolor=c, lw=2.5, zorder=3)
        ax.text(v, y + 0.32, fmt.format(v), ha="center", fontsize=12, color=c, weight="bold")
        ax.text(xlim[0], y - 0.38, lab, fontsize=11.5, color=c)
    ax.set_xlim(*xlim); ax.set_ylim(-0.8, len(items) - 0.2)
    ax.tick_params(axis="x", labelsize=11)

# 1 HP split of SNVs
ax = axes[0, 0]
dots(ax, [("diplosim（設定 0.5；5 棵樹 0.490–0.507）", 0.5, SIM, False),
          ("HG008 ONT 1+1 區（2,428／4,860）", 2428 / 4860, REAL, False)], (0.3, 0.7), "{:.3f}")
frame(ax, "① SNV 在 HP2 的比例", "一致", "文獻：COLO829 0.993、HG008 0.97（HP1:HP2 比值，lab_report 11-06）。\n限制：PRCGAP 7／8 株區段間變異大於隨機。")

# 2 clone proportions: sorted, Dirichlet(1) K=4 expected order statistics vs HG008 119 cells
ax = axes[0, 1]
K = 4
expect = [sum(1 / j for j in range(i, K + 1)) / K for i in range(1, K + 1)]
hg = sorted([63 / 119, 32 / 119, 16 / 119, 8 / 119], reverse=True)
x = range(K)
ax.bar([i - 0.2 for i in x], expect, width=0.38, color=SIM, label="Dirichlet(1) 期望值")
ax.bar([i + 0.2 for i in x], hg, width=0.38, color=REAL, label="HG008 119 顆細胞")
for i in x:
    ax.text(i - 0.2, expect[i] + 0.015, f"{expect[i]:.2f}", ha="center", fontsize=10.5, color=SIM)
    ax.text(i + 0.2, hg[i] + 0.015, f"{hg[i]:.2f}", ha="center", fontsize=10.5, color=REAL)
ax.set_xticks(list(x)); ax.set_xticklabels(["最大群", "第 2", "第 3", "最小群"], fontsize=11)
ax.set_ylim(0, 0.68); ax.spines["left"].set_visible(True); ax.set_yticks([0, 0.25, 0.5]); ax.tick_params(labelsize=11)
ax.legend(fontsize=10.5, frameon=False, loc="upper right")
frame(ax, "② clone 比例（4 群，由大到小）", "一致", "HG008：119 顆單細胞分 4 個互斥群 63／32／16／8（lab_report 11-07）。\n文獻：沒找到支持或否定 Dirichlet(1) 的研究。只有一例、細胞株。")
ax.set_yticks([0, 0.25, 0.5])

# 3 tree shape, 3 clones
ax = axes[0, 2]
dots(ax, [("diplosim 3 群：300 個 seed 中 205 個是直線", 205 / 300, SIM, False),
          ("單細胞 AML 123 人（Morita 2020）", 0.55, LIT, True)], (0, 1), "{:.0%}")
frame(ax, "③ 樹形：3 群時直線的比例", "差不多（文獻未核對）", "HG008 沒有 3 群的可比數字。diplosim 每節點最多 2 個子節點；\nCONIPHER 原文的理由是組合學，不是生物學（Frankell 2023，已核對）。")

# 4 truncal fraction
ax = axes[0, 3]
dots(ax, [("diplosim 預設 prop_truncal_snvs", 0.5, SIM, False),
          ("HG008 8 株：7,784／12,580", 7784 / 12580, REAL, False),
          ("Laks 2019 OV2295（3 株）", 0.28, LIT, True)], (0, 1), "{:.2f}")
frame(ax, "④ truncal SNV 比例", "隨資料而變", "比例隨取樣設計、株數、培養時間而變，不是常數。\nCONIPHER 附帶的 TRACERx 表是隨機產生的（README:48），不能當證據。")

# 5 terminal branch length CV (8 leaves)
ax = axes[1, 0]
ax.hlines(1, 0.422, 1.301, color=SIM, lw=10, alpha=0.35)
ax.scatter(0.776, 1, s=170, color=SIM, zorder=3); ax.text(0.776, 1.32, "0.78", ha="center", fontsize=12, color=SIM, weight="bold")
ax.text(0.1, 0.62, "diplosim 8 葉樹：中位數，帶＝95% 範圍（514 棵）", fontsize=11.5, color=SIM)
ax.scatter(0.383, 0, s=170, color=REAL, zorder=3); ax.text(0.383, 0.32, "0.38", ha="center", fontsize=12, color=REAL, weight="bold")
ax.text(0.1, -0.38, "HG008 8 株（第 1.2 百分位）", fontsize=11.5, color=REAL)
ax.set_xlim(0.1, 1.5); ax.set_ylim(-0.8, 1.8); ax.tick_params(axis="x", labelsize=11)
frame(ax, "⑤ 末端枝長的變異係數（CV）", "不一致", "HG008 末端枝長度太平均（lab_report 11-07 comparison.tsv）。\n可能原因：選殖後培養期的突變讓末端枝變平均（推論）。")

# 6 depth VMR
ax = axes[1, 1]
dots(ax, [("diplosim（Poisson）", 1.01, SIM, False),
          ("T2T-CHM13 HiFi", 1.42, LIT, True),
          ("T2T-CHM13 ONT", 2.48, LIT, True),
          ("HG008 ONT 1+1 區", 4.66, REAL, False)], (0, 5.3))
frame(ax, "⑥ 深度離散度 VMR（Poisson＝1）", "模擬偏乾淨", "真實 long read 也不是 Poisson。屬觀測面，diplosim 刻意不模擬（N1）。\nT2T 數字換算方式未核對。")

# 7 HP read split dispersion
ax = axes[1, 2]
dots(ax, [("diplosim（binomial）", 1.0, SIM, False),
          ("HG008 ONT 1+1 區", 2.93, REAL, False)], (0, 3.5))
frame(ax, "⑦ 兩條 HP 的 read 分配離散度", "模擬偏乾淨", "binomial＝1。真實較散，含 phasing／haplotag 誤差。\nhaploclone HP 模式只用 binomial → inverse crime 風險。")

# 8 tagged reads
ax = axes[1, 3]
dots(ax, [("diplosim", 1.0, SIM, False),
          ("HG008 ONT 1+1 區", 0.772, REAL, False)], (0, 1.12), "{:.0%}")
frame(ax, "⑧ 有 HP 標籤的 read 比例", "模擬偏乾淨", "真實約 1／4 的 read 判不出 HP。\n所以模擬中 HP 的資訊是真實的上限。")

handles = [Line2D([], [], marker="o", ls="", ms=11, color=SIM, label="diplosim"),
           Line2D([], [], marker="o", ls="", ms=11, color=REAL, label="HG008 實測"),
           Line2D([], [], marker="o", ls="", ms=11, mfc="white", mec=LIT, mew=2, label="文獻（未核對）")]
fig.legend(handles=handles, loc="lower right", ncol=3, fontsize=12, frameon=False, bbox_to_anchor=(0.985, 0.005))
fig.text(0.04, 0.015, "來源細節：research/literature/surveys/sim_standards_2026-11-19/summary.md；lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/。",
         fontsize=10.5, color="#6B7280")
fig.savefig(sys.argv[1])
print("wrote", sys.argv[1])
