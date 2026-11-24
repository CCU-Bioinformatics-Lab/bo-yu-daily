"""Figure for README §3: the three reasons c08 reconstructions fail, one real tree each.
Usage: python3 plot_three_problems.py  -> three_problems.png (reads per_run.tsv, per_tree.tsv, path_tree7.tsv)"""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import numpy as np

HERE = Path(__file__).resolve().parent
W = Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c08_clone3/work")
fm.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
INK, MUT, GRN, RED, A, B, TR = "#1F2A37", "#6B7780", "#2F8F6A", "#D23A2E", "#1B7F8C", "#D8A31E", "#C9D1D6"


def read(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def hist(ax, s, merged_ccf, merged_label):
    truth = {r["mutation_id"]: r for r in read(W / f"in{s}" / "truth.tsv")}
    tt = sorted(read(W / f"in{s}" / "truth_tree.tsv"), key=lambda r: -float(r["true_ccf"]))
    obs = {}
    for r in read(W / f"in{s}" / "data_hp.tsv"):
        k = "1" if r["snv_hp"] == "HP1" else "2"
        a, n = int(r[f"alt_hp{k}"]), int(r[f"alt_hp{k}"]) + int(r[f"ref_hp{k}"])
        obs.setdefault(truth[r["mutation_id"]]["clone"], []).append(min(a / max(n, 1) / float(r["tumour_content"]), 1.25))
    bins = np.linspace(0, 1.25, 51)
    for r, col in zip(tt, (TR, A, B)):
        ccf = float(r["true_ccf"])
        lab = f"主幹 CCF 1.00（{len(obs[r['clone']])} 個）" if ccf == 1 else f"真值 CCF {ccf:.2f}（{len(obs[r['clone']])} 個）"
        ax.hist(obs[r["clone"]], bins=bins, color=col, alpha=0.75, label=lab)
    top = ax.get_ylim()[1]
    ax.set_ylim(0, top * 1.55)
    ax.axvline(merged_ccf, color=RED, lw=2, ls="--", ymax=0.68)
    ax.text(merged_ccf + 0.02, top * 0.98, merged_label, color=RED, ha="left", va="top", fontsize=10.5)
    ax.set_xlabel("每個 SNV 觀測到的 CCF（所在 HP 的 alt read 比例 ÷ purity）", fontsize=10)
    ax.set_ylabel("SNV 個數", fontsize=10)
    ax.legend(fontsize=9.5, frameon=False, loc="upper left", handlelength=1.2, borderaxespad=0.2)
    ax.set_xlim(0, 1.25)


run = {(int(r["tree"]), int(r["seed"])): r for r in read(HERE / "per_run.tsv")}
tree = {int(r["tree"]): r for r in read(HERE / "per_tree.tsv")}
fig, ax = plt.subplots(2, 3, figsize=(16.5, 9), gridspec_kw=dict(height_ratios=[1, 1]))
titles = ["① 資料分不出來：第 4 棵（10 棵中 3 棵）", "② 評分偏好併群：第 3 棵（10 棵中 2 棵）", "③ 搜尋走不到：第 7 棵（10 棵中 3 棵）"]
for a, t in zip(ax[0], titles):
    a.set_title(t, fontsize=14, fontweight="bold", color=INK, loc="left", pad=10)

# 1: information limit, tree 4
hist(ax[0, 0], 4, 0.39, "重建：併成 0.39")
a = ax[1, 0]
pen = math.log(1000)
vals = [float(tree[4]["dL3"]), pen]
a.bar(["多分一群\n資料多給的分數", "多一群至少要\n多拿的分數（BIC）"], vals, color=[A, MUT], width=0.55)
for i, v in enumerate(vals):
    a.text(i, v + 0.15, f"{v:+.1f}", ha="center", fontsize=12, color=INK)
a.set_ylim(0, 9); a.set_ylabel("分數差（log likelihood）", fontsize=10)
a.set_title("兩群的 SNV 幾乎完全重疊，資料不支持「是兩群」", fontsize=11, color=INK, loc="left")

# 2: scoring, tree 3
hist(ax[0, 1], 3, 0.45, "重建：併成 0.45")
a = ax[1, 1]
r = run[(3, 1)]
vals = [float(tree[3]["dL3"]), float(r["d_data"]), float(r["d_prior"]), float(r["d_total"])]
labs = ["混合模型\n（不指定每個 SNV）\n多分一群", "read 計數", "prior\n（分群項）", "合計"]
a.bar(labs, vals, color=[GRN, GRN, RED, RED], width=0.6)
for i, v in enumerate(vals):
    a.text(i, v + (8 if v > 0 else -8), f"{v:+.0f}", ha="center", va="bottom" if v > 0 else "top", fontsize=12, color=INK)
a.axhline(0, color=INK, lw=0.8); a.axvline(0.5, color=MUT, lw=0.8, ls=":")
a.set_ylim(-420, 230); a.set_ylabel("分數差（log）；正值＝支持分成 3 群", fontsize=10)
a.text(2.55, 120, "haploclone 的評分：\n真值樹 − 重建樹", ha="center", fontsize=10, color=MUT)
a.set_title("資料支持 3 群，但 prior 扣的分比資料給的多", fontsize=11, color=INK, loc="left")

# 3: search, tree 7
hist(ax[0, 2], 7, 0.12, "重建：併成 0.12")
a = ax[1, 2]
p = read(HERE / "path_tree7.tsv")
x, y = [int(q["n_moved"]) for q in p], [float(q["score_minus_map"]) for q in p]
a.plot(x, y, "-o", color=INK, ms=4)
a.axhline(0, color=MUT, lw=0.8, ls=":")
lo, hi = min(range(len(y)), key=lambda i: y[i]), max(range(len(y)), key=lambda i: y[i])
a.annotate("重建停在這裡\n（2 群）", (0, 0), (60, -22), fontsize=10, color=RED, arrowprops=dict(arrowstyle="->", color=RED))
a.annotate(f"先變低 {y[lo]:.0f}", (x[lo], y[lo]), (x[lo] + 45, y[lo] - 3), fontsize=10, color=RED, arrowprops=dict(arrowstyle="->", color=RED))
a.annotate(f"3 群的樹：{y[hi]:+.0f}\n（沒走到）", (x[hi], y[hi]), (x[hi] + 55, y[hi] + 3), fontsize=10, color=GRN, arrowprops=dict(arrowstyle="->", color=GRN))
a.set_xlabel("從併掉的那群，搬幾個 SNV 到新的一群（CCF 低的先搬）", fontsize=10)
a.set_ylabel("haploclone 的評分 − 重建樹的分數（log）", fontsize=10)
a.set_ylim(-36, 50)
a.set_title("更高分的 3 群樹存在，但一次搬一個 SNV 要先走下坡", fontsize=11, color=INK, loc="left")

for a in ax.ravel():
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(labelsize=9)
fig.text(0.01, 0.005, "實際結果。diplosim 3 群、60×、purity 0.9、1,000 個 SNV、全部 1+1；haploclone 加 HP（A1），每棵樹 seed 1。直方圖的虛線是重建樹把兩群併成一群後的 CCF。",
         fontsize=9.5, color=MUT)
fig.tight_layout(rect=(0, 0.025, 1, 1), w_pad=2.5, h_pad=2)
fig.savefig(HERE / "three_problems.png", dpi=150)
