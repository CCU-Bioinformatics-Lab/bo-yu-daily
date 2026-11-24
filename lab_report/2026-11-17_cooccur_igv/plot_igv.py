"""IGV-style comparison (README §3): HG008 ONT reads at one truncal x L111 pair vs diplosim reads at one 0.54 x 0.36 pair.
Usage: python3 plot_igv.py -> igv_real_vs_sim.png (reads real_reads.tsv)"""
import csv, random
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
fm.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
INK, MUT, RED, READ, GRP = "#1F2A37", "#5A6A62", "#D23A2E", "#BCC7C0", "#EEF2EF"


def site(ax, x, y, call, w):
    if call == "A":
        ax.add_patch(Rectangle((x - w / 2, y - 0.38), w, 0.76, fc=RED, ec=RED, lw=0.8, zorder=3))
    elif call == "R":
        ax.add_patch(Rectangle((x - w / 2, y - 0.38), w, 0.76, fc="white", ec=RED, lw=1.2, zorder=3))
    elif call == "D":
        ax.plot([x - w / 2, x + w / 2], [y, y], color=INK, lw=2.5, zorder=3)
    elif call == "O":
        ax.add_patch(Rectangle((x - w / 2, y - 0.38), w, 0.76, fc="#7B8A99", ec="#7B8A99", lw=0.8, zorder=3))


def lane(ax, y, title, n):
    ax.text(0.0, y + 0.2, f"{title}（{n} 條）", transform=ax.get_yaxis_transform(), ha="left", va="bottom",
            fontsize=11, color=INK, fontweight="bold")


fig, (axL, axR) = plt.subplots(1, 2, figsize=(17, 11.5), gridspec_kw=dict(width_ratios=[1.15, 1]))

# ---------- left: real HG008 ONT ----------
S1, S2 = 99466040, 99470704
rows = list(csv.DictReader(open(HERE / "real_reads.tsv"), delimiter="\t"))
groups = [("兩個都 alt", lambda a, b: a == "A" and b == "A"),
          ("只有 truncal alt", lambda a, b: a == "A" and b == "R"),
          ("只有 L111 alt", lambda a, b: a == "R" and b == "A"),
          ("兩個都 ref（多半是另一條 HP 的 read）", lambda a, b: a == "R" and b == "R"),
          ("只蓋到一個 SNV", lambda a, b: "-" in (a, b)),
          ("位點上是缺失或別的鹼基", lambda a, b: "-" not in (a, b) and ("D" in (a, b) or "O" in (a, b)))]
lo = min(int(r["start"]) for r in rows); hi = max(int(r["end"]) for r in rows)
lo, hi = max(lo, S1 - 25000), min(hi, S2 + 25000)
y, w = 0, (hi - lo) * 0.006
for title, sel in groups:
    g = [r for r in rows if sel(r["snv1"], r["snv2"])]
    y += 1.2; lane(axL, -y + 0.6, title, len(g))
    for r in sorted(g, key=lambda r: int(r["start"])):
        y += 1
        s, e = max(int(r["start"]), lo), min(int(r["end"]), hi)
        axL.add_patch(Rectangle((s, -y - 0.32), e - s, 0.64, fc=READ, ec="none", zorder=1))
        site(axL, S1, -y, r["snv1"], w); site(axL, S2, -y, r["snv2"], w)
    y += 0.6
axL.set_xlim(lo, hi); axL.set_ylim(-y - 0.5, 3.4)
for x, lab in ((S1, "SNV1 truncal（CCF 1.0）"), (S2, "SNV2 L111（CCF 0.93）")):
    axL.axvline(x, color=RED, lw=0.6, ls=":", zorder=0); axL.text(x + (-1 if "SNV1" in lab else 1) * 300, 1.0, lab, ha="right" if "SNV1" in lab else "left", va="bottom", fontsize=11, color=RED)
axL.set_yticks([]); axL.set_xlabel(f"chr3 位置（kb；兩個 SNV 相距 {(S2 - S1) / 1000:.1f} kb）", fontsize=11)
axL.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:,.0f}"))
axL.set_title("真實：HG008 ONT（實際 read，MAPQ ≥ 20）", fontsize=14, fontweight="bold", loc="left", color=INK)

# ---------- right: diplosim ----------
# tree 3 of /bip8_disk/boyu114/clone3_group_2026-11-17/d5.3 (m982 in 0.54 clone, m908 in 0.36 clone, HP2, 10,145 bp)
L, d = 33000, 10145
P1, P2 = 0, d
cnt = {"AA": 7, "AR": 3, "RA": 0, "RR": 13}
groups = [("兩個都 alt", "AA"), ("只有 0.54 群 alt", "AR"), ("只有 0.36 群 alt", "RA"), ("兩個都 ref（同一條 HP 的 normal 或沒帶的細胞）", "RR")]
rnd = random.Random(1)
y, w = 0, 30000 * 0.006 * 1.15
for title, k in groups:
    y += 1.2; lane(axR, -y + 0.6, title, cnt[k])
    for _ in range(cnt[k]):
        y += 1
        s = rnd.uniform(P2 - L, P1)            # 示意：模擬沒有 read 位置，只為了畫出「一條 read 跨過兩個 SNV」
        axR.add_patch(Rectangle((s, -y - 0.32), L, 0.64, fc=READ, ec="none", zorder=1))
        site(axR, P1, -y, k[0], w); site(axR, P2, -y, k[1], w)
    y += 0.6
for title, note in (("只蓋到一個 SNV", "不產生（單點計數另外算，見下方）"), ("另一條 HP 的 read", "不產生"), ("缺失、別的鹼基、HP 標錯", "不產生（沒有定序錯誤）")):
    y += 1.2; axR.text(0.0, -y + 0.8, f"{title}：{note}", transform=axR.get_yaxis_transform(), fontsize=11, color=MUT, fontweight="bold")
    y += 0.4
y += 1.6
axR.text(0.0, -y + 0.8, "單點計數（同一兩個 SNV，另外隨機產生）：", transform=axR.get_yaxis_transform(), fontsize=11, color=INK, fontweight="bold")
axR.text(0.0, -y - 0.6, "0.54 群 SNV：HP2 30 條 read，13 條 alt（43%）；跨兩點的 read 裡 10／23（43%）", transform=axR.get_yaxis_transform(), fontsize=10.5, color=INK)
axR.text(0.0, -y - 1.9, "0.36 群 SNV：HP2 38 條 read，5 條 alt（13%）；跨兩點的 read 裡 7／23（30%）", transform=axR.get_yaxis_transform(), fontsize=10.5, color=RED)
y += 2.6
axR.set_xlim(P2 - L - 2000, P1 + L + 2000); axR.set_ylim(-y - 0.5, 3.4)
for x, lab in ((P1, "SNV1 0.54 群"), (P2, "SNV2 0.36 群")):
    axR.axvline(x, color=RED, lw=0.6, ls=":", zorder=0); axR.text(x + (-1 if "SNV1" in lab else 1) * 500, 1.0, lab, ha="right" if "SNV1" in lab else "left", va="bottom", fontsize=11, color=RED)
axR.set_yticks([]); axR.set_xticks([])
axR.set_xlabel(f"模擬沒有 read 位置：read 長一律 33 kb，左右位置是畫圖時隨意放的（兩個 SNV 相距 {d / 1000:.1f} kb）", fontsize=11)
axR.set_title("模擬：diplosim 3 群第 3 棵樹（只有 4 種 pattern 的計數）", fontsize=14, fontweight="bold", loc="left", color=INK)

for ax in (axL, axR):
    ax.spines[["top", "right", "left"]].set_visible(False)
h = [Rectangle((0, 0), 1, 1, fc=RED, ec=RED), Rectangle((0, 0), 1, 1, fc="white", ec=RED), Rectangle((0, 0), 1, 1, fc="#7B8A99"),
     plt.Line2D([0], [0], color=INK, lw=2.5), Rectangle((0, 0), 1, 1, fc=READ)]
fig.legend(h, ["alt", "ref", "別的鹼基", "缺失", "一條 read"], loc="lower center", ncol=5, fontsize=11, frameon=False)
fig.tight_layout(rect=(0, 0.04, 1, 1), w_pad=3)
fig.savefig(HERE / "igv_real_vs_sim.png", dpi=130)
