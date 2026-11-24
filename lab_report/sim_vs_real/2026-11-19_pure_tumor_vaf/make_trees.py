#!/usr/bin/env python3
"""Trees behind HG008-like VAF: HG008 reference tree vs the diplosim trees whose VAF is closest (2026-11-19).

Usage: python3 make_trees.py SIM_DIR OUT_PNG
SIM_DIR holds c54_s* (3 clones) and n5_s* (5 clones): diplosim --n-snv 5000 --coverage 54, purity 1.
Closeness = Kolmogorov–Smirnov distance between VAF distributions (simulated SNVs filtered: alt >= 3, VAF >= 0.07).
HG008 tree: CCF from 119 p23 single cells (lab_report/hg008_tree/2026-11-07_hg008_sc_check); SNV counts = ONT ClairS
PASS 1+1 SNVs with that reference layer (/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv).
"""
import bisect, csv, sys, collections
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc")
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]
REAL, SIM = "#C2410C", "#2563EB"
BINS = [i / 40 for i in range(41)]
sim_dir = Path(sys.argv[1])

real = sorted(int(x["alt_counts"]) / (int(x["alt_counts"]) + int(x["ref_counts"]))
              for x in csv.DictReader(open("/bip8_disk/boyu114/hg008_haploclone/input/data.tsv"), delimiter="\t"))

def ks(a, b):
    return max(abs(bisect.bisect_right(a, p) / len(a) - bisect.bisect_right(b, p) / len(b)) for p in sorted(set(a + b))[::3])

def load(d):
    rows = list(csv.DictReader(open(d / "diplosim.tsv"), delimiter="\t"))
    vaf = sorted(int(x["VAR_COUNT"]) / int(x["DEPTH"]) for x in rows
                 if int(x["DEPTH"]) and int(x["VAR_COUNT"]) >= 3 and int(x["VAR_COUNT"]) / int(x["DEPTH"]) >= 0.07)
    ccf = {x["CLUSTER"]: float(x["TRUE_CCF"]) for x in rows}
    edges = [(e["Parent"], e["Child"], int(e["SNVs"])) for e in csv.DictReader(open(d / "diplosim_treeedges.tsv"), delimiter="\t")]
    return vaf, ccf, edges

def best(prefix, k=3):
    out = []
    for d in sorted(sim_dir.glob(f"{prefix}_s*")):
        if (d / "diplosim.tsv").exists():
            vaf, ccf, edges = load(d)
            out.append((ks(real, vaf), d.name.split("_s")[1], vaf, ccf, edges))
    out.sort(key=lambda t: t[0])
    return out[:k], len(out)

def draw_tree(ax, nodes, edges, trunk_snv, title, color):
    """nodes: id -> (label, ccf); edges: (parent, child, edge_label) among tumour clones; root = trunk clone."""
    kids = collections.defaultdict(list)
    for p, c, _ in edges: kids[p].append(c)
    root = next(n for n in nodes if all(c != n for _, c, _ in edges))
    pos, slot = {}, [0]
    def place(n, depth):
        if not kids[n]:
            pos[n] = (slot[0] * 2.4, -depth); slot[0] += 1
        else:
            for c in sorted(kids[n], key=lambda c: -nodes[c][1]): place(c, depth + 1)
            xs = [pos[c][0] for c in kids[n]]; pos[n] = (sum(xs) / len(xs), -depth)
    place(root, 0)
    for p, c, lab in edges:
        (x0, y0), (x1, y1) = pos[p], pos[c]
        ax.plot([x0, x1], [y0, y1], color="#9CA3AF", lw=2.2, zorder=1)
        ax.text((x0 + x1) / 2 - 0.12, (y0 + y1) / 2, lab, fontsize=11, color="#111827", va="center", ha="right")
    for n, (lab, f) in nodes.items():
        x, y = pos[n]
        ax.scatter(x, y, s=120 + 520 * f, color=color, alpha=0.2 + 0.75 * f, edgecolor=color, lw=1.5, zorder=2)
        extra = f"（truncal {trunk_snv}）" if n == root else ""
        ax.text(x + 0.2, y, f"{lab}  CCF {f:.2f}{extra}", va="center", ha="left", fontsize=10.5, color=color, weight="bold")
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
    ax.set_xlim(min(xs) - 1.2, max(xs) + 2.6); ax.set_ylim(min(ys) - 0.5, 0.5)
    ax.axis("off"); ax.set_title(title, fontsize=13, loc="left", weight="bold")

def sim_tree(ccf, edges):
    tumour = {c for _, c, _ in edges}
    normal = [p for p, _, _ in edges if p not in tumour][0]
    trunk = next((c, n) for p, c, n in edges if p == normal)
    nodes = {c: (f"clone {c}", ccf.get(c, 0.0)) for c in tumour}
    return nodes, [(p, c, f"{n:,}") for p, c, n in edges if p != normal], f"{trunk[1]:,}"

fig = plt.figure(figsize=(20, 15), dpi=120)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1], width_ratios=[1, 1, 1, 1], hspace=0.42, wspace=0.12,
                      left=0.03, right=0.99, top=0.9, bottom=0.04)
fig.suptitle("VAF 長得像 HG008 的 diplosim 樹，長什麼樣子？", fontsize=24, weight="bold", x=0.03, ha="left")
fig.text(0.03, 0.925, "從 200 棵 diplosim 樹中，挑 VAF 分布最接近 HG008 ONT 的 3 棵（KS 距離最小），畫出它們的真值樹。圓越大越深＝CCF 越高；邊上的數字＝這條邊新增的 SNV 數；trunk 括號＝truncal SNV 數。",
         fontsize=13, color="#374151")

# HG008 reference tree
ax = fig.add_subplot(gs[0, 0])
hg_nodes = {"T": ("trunk", 1.0), "A": ("L111", 111 / 119), "B": ("L48", 48 / 119),
            "C": ("L16", 16 / 119), "E": ("3E4 側", 8 / 119)}
hg_edges = [("T", "A", "136"), ("A", "B", "5"), ("B", "C", "2"), ("T", "E", "?")]
draw_tree(ax, hg_nodes, hg_edges, "3,845", "① HG008 參考樹（p23；CCF 來自 119 顆單細胞）", REAL)
ax = fig.add_subplot(gs[0, 1]); ax.axis("off")
ax.text(0.0, 0.85, "• 一開始就分岔：0.93 對 0.07\n• 主幹上再一條直線：0.93 → 0.40 → 0.13\n• 約 96% 已標記的 SNV 在 truncal\n• 深層分支 SNV 很少（ClairS 漏掉低 VAF）\n• 另有 1,646 個 SNV 不在 8 株名單，未標記",
        transform=ax.transAxes, fontsize=13, va="top", ha="left", color="#374151", linespacing=1.7)

ax = fig.add_subplot(gs[0, 2:4])
ax.hist(real, bins=BINS, color=REAL, alpha=0.85, edgecolor="white")
ax.set_title("HG008 ONT 的 VAF（對照用）", fontsize=13, loc="left", weight="bold")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_xlim(0, 1); ax.set_xlabel("VAF", fontsize=12)

for row, (prefix, lab) in enumerate([("c54", "3 群（目前固定設定）"), ("n5", "5 群（和 HG008 的節點數相近）")], start=1):
    picks, n = best(prefix)
    for j, (d, seed, vaf, ccf, edges) in enumerate(picks):
        ax = fig.add_subplot(gs[row, j])
        nodes, e, trunk = sim_tree(ccf, edges)
        draw_tree(ax, nodes, e, trunk, f"{'②③④⑤⑥⑦'[(row - 1) * 3 + j]} {lab}：seed {seed}（KS {d:.3f}）", SIM)
    ax = fig.add_subplot(gs[row, 3])
    for j, (d, seed, vaf, ccf, edges) in enumerate(picks):
        ax.hist(vaf, bins=BINS, histtype="step", lw=1.8, color=SIM, alpha=[1, 0.7, 0.45][j], density=True, label=f"seed {seed}")
    ax.hist(real, bins=BINS, histtype="step", lw=2.6, color=REAL, density=True, label="HG008")
    ax.set_xlim(0, 1); ax.set_yticks([]); ax.legend(fontsize=10.5, frameon=False)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.set_title(f"左邊 3 棵的 VAF 對 HG008（共 {n} 棵中最接近）", fontsize=12.5, loc="left", weight="bold")
fig.savefig(sys.argv[2])
for prefix in ("c54", "n5"):
    picks, n = best(prefix)
    for d, seed, vaf, ccf, edges in picks:
        print(prefix, seed, round(d, 3), [(p, c, k, round(ccf.get(c, 0), 2)) for p, c, k in edges])
