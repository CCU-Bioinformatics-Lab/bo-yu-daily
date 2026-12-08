"""12-02 deck page 8 (sweep-topology, appendix): only the truncal fraction changes; the true-tree shape barely moves.

Picture + numbers only (user 2026-11-28). Data: lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/
summary_by_bin.tsv (read below, not hardcoded). Trees are the simulator's true trees (no reconstruction, Q3).
Shape rule: main clone with 2 children = branch.
Top: one strip with the fixed settings (the only explanatory text).
Left: the two shapes as small tree icons (MRCA white circle, subclones c1 green / c2 purple, page 5/7 style), each
in a tint of its bar colour, with the overall % (ALL row) in large type.
Right: one 100% stacked bar per truncal bin, linear | branch, % written on the bar.
Text on the figure: fixed-settings strip, bin numbers, %, "truncal 比例", "MRCA", "subclone" (under the linear icon).
Details (Q3, program order, SNVs per subclone, PCAWG) are in the notes.
Previous version: scratchpad gen_sweep_topology.before_simple.py.
"""
import csv
from pathlib import Path
from slidekit import S, page, write_page

TSV = Path("../../lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/summary_by_bin.tsv")
rows = list(csv.DictReader(TSV.open(encoding="utf-8"), delimiter="\t"))
ALL = next(r for r in rows if r["bin"] == "ALL")
BINS = [r for r in rows if r["bin"] != "ALL"]
N = int(ALL["n"])
SEEDS = 10_000                # README: seeds 1-10,000, 3 failed -> N succeeded
LIN, BR = "c5", "c3"          # bar colours: linear / branch


def pct(r):
    """Rounded linear % and branch % that add to 100."""
    pl = round(100 * int(r["linear"]) / int(r["n"]))
    return pl, 100 - pl


def span(r):
    a, b = r["bin"].split("-")
    return f"{a}–{b}"


W, H = 1200, 480
s = S("sweep-topology", W, H)

# fixed-settings strip ------------------------------------------------------------------------------------------
s.rect(0, 0, W, 52, "panel", r=10)
s.text(W / 2, 34, f"模擬固定參數：3 個 clone｜1,000 個 SNV｜深度 40×｜purity 1.0｜{SEEDS:,} 次", "h", "middle", "ink")

# left: tree icons + overall % ----------------------------------------------------------------------------------
MR, SR = 26, 19


def mrca(x, y):
    s.circle(x, y, MR, "on", "ink", 3.5)


def sub(x, y, col):
    s.circle(x, y, SR, col, None, op=0.25)
    s.circle(x, y, SR, None, col, 4)


def link(p, rp, q, rq, col):
    import math
    dx, dy = q[0] - p[0], q[1] - p[1]
    d = math.hypot(dx, dy)
    ux, uy = dx / d, dy / d
    s.arrow(p[0] + ux * (rp + 4), p[1] + uy * (rp + 4), q[0] - ux * (rq + 6), q[1] - uy * (rq + 6),
            c=col, sw=4, head=12)


PX, PW = 0, 330
ALL_L, ALL_B = pct(ALL)
# shared range label above the two boxes (same style as the bin labels)
lo, hi = BINS[0]["bin"].split("-")[0], BINS[-1]["bin"].split("-")[1]
s.text(PX + PW / 2, 86, f"{lo}–{hi}", "h", "middle", "ink")

# linear: MRCA -> subclone -> subclone
BY = 98
s.rect(PX, BY, PW, 182, LIN, None, r=14, op=0.13)
s.rect(PX, BY, PW, 182, None, LIN, r=14, sw=3)
m, a, b = (66, BY + 46), (166, BY + 46), (262, BY + 46)
link(m, MR, a, SR, LIN); link(a, SR, b, SR, LIN)
mrca(*m); sub(*a, "c1"); sub(*b, "c2")
s.text(m[0], BY + 100, "MRCA", "s", "middle", "ink")
s.text((a[0] + b[0]) / 2, BY + 100, "subclone", "s", "middle", "ink")
s.raw(f'<g transform="translate({PW / 2:.1f},{BY + 162:.1f}) scale(1.7)">'
      f'<text x="0" y="0" class="big" text-anchor="middle" style="fill:var(--{LIN})">{ALL_L}%</text></g>')

# branch: MRCA -> two subclones
BY2 = 292
s.rect(PX, BY2, PW, 182, BR, None, r=14, op=0.13)
s.rect(PX, BY2, PW, 182, None, BR, r=14, sw=3)
m, a, b = (96, BY2 + 58), (226, BY2 + 30), (226, BY2 + 86)
link(m, MR, a, SR, BR); link(m, MR, b, SR, BR)
mrca(*m); sub(*a, "c1"); sub(*b, "c2")
s.raw(f'<g transform="translate({PW / 2:.1f},{BY2 + 162:.1f}) scale(1.7)">'
      f'<text x="0" y="0" class="big" text-anchor="middle" style="fill:#A87B0E">{ALL_B}%</text></g>')

# right: 100% stacked bars ---------------------------------------------------------------------------------------
LX = 470                      # bin label centre
X0, X1 = 572, 1190            # bar extent
BH, GAP = 64, 15
Y0 = 98
s.text(LX, 86, "truncal 比例", "h", "middle", "ink")
for i, r in enumerate(BINS):
    y = Y0 + i * (BH + GAP)
    pl, pb = pct(r)
    xm = X0 + (X1 - X0) * pl / 100
    s.text(LX, y + BH / 2 + 10, span(r), "big", "middle", "ink")
    s.rect(X0, y, xm - X0, BH, LIN, None, r=0)
    s.rect(xm, y, X1 - xm, BH, BR, None, r=0)
    s.line(xm, y, xm, y + BH, "on", 3)
    s.text((X0 + xm) / 2, y + BH / 2 + 11, f"{pl}%", "big", "middle", "on")
    s.text((xm + X1) / 2, y + BH / 2 + 11, f"{pb}%", "big", "middle", "ink")

lpcts = [float(r["linear_pct"]) for r in BINS]
TITLE = "只改 truncal 比例：演化樹比例幾乎不變"
NOTES = (f"先講結論：truncal 比例從低到高，直線樹和分支樹的比例幾乎不變。"
         f"固定 3 個 clone、1,000 個 SNV、深度 40、purity 1，跑 {SEEDS:,} 次，成功 {N:,} 次。"
         "比的是模擬器直接產生的真值樹，沒有重建。"
         f"五個區間的直線都在 {min(lpcts):.0f} 到 {max(lpcts):.0f}%；全部是 {ALL_L}% 直線、{ALL_B}% 分支。"
         "樹形不變，是因為 diplosim 先產生樹、再切 SNV（topology.rs 第 109 行，再到 evolution.rs 第 273 行），這是程式順序造成的，不代表真實腫瘤。"
         f"只有每個 subclone 的 SNV 數跟著變，中位數從 {BINS[0]['median_snvs_per_subclone']} 個"
         f"降到 {BINS[-1]['median_snvs_per_subclone']} 個。"
         "真實腫瘤可能有相關：PCAWG 裡 subclone 越多，clonal 比例越低，這是我們的再分析。第 10、11 頁再講。")
print("notes chars:", len(NOTES))
write_page("sweep-topology", page("sweep-topology", TITLE, s, notes=NOTES))
