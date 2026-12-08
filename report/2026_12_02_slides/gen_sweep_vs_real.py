"""12-02 deck page 9 (sweep-vs-real, appendix): all trees with >= 3 clones (user 2026-11-30: "不分clone數量"), class share by truncal bin, real data (TCGA, TRACERx); diplosim and Morita 2020 removed (user 2026-11-30).

Numbers and pictures only (user 2026-11-30). Same visual language as page 8 (gen_sweep_topology.py):
MRCA white circle, subclone c1 / c2 circles, linear = c5, branch = c3, 100% stacked bars, large %.
Middle segment (grey) = mixed tree: has both a branch and a linear chain (Tree score r 0.25-0.75); legend icon = branch first, then linear.
Data (read below, not hardcoded):
  diplosim: lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology/summary_by_bin.tsv (true trees, no reconstruction)
  TCGA / TRACERx: lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/class_by_truncal_tertile.tsv,
  rows type == ALL and N_set == N>=3 (reconstructed trees; branch = star class r > 0.75).
Text on the figure: data names, "truncal 比例", bin ranges, % (no n, user 2026-11-30).
"""
import csv
import math
from pathlib import Path
from slidekit import S, page, write_page, lib

LAB = Path("../../lab_report/sim_vs_real")


def read(p):
    return list(csv.DictReader(p.open(encoding="utf-8"), delimiter="\t"))


sim = read(LAB / "2026-11-27_truncal_sweep_topology/summary_by_bin.tsv")
SIM_ALL = next(r for r in sim if r["bin"] == "ALL")
real = [r for r in read(LAB / "2026-11-30_truncal_vs_treeshape/class_by_truncal_tertile.tsv")
        if r["type"] == "ALL" and r["N_set"] == "N>=3"]


def span(a_b):
    a, b = a_b.split("-")
    return f"{a}–{b}"


def group(name, rows):
    bars = [dict(rng=span(r["truncal_range"]), n=int(r["n"]), lin=int(r["linear"]), mix=int(r["mixed"]),
                 br=int(r["star"])) for r in sorted(rows, key=lambda r: r["truncal_tertile"])]
    return name, bars


GROUPS = [
    group("TCGA", [r for r in real if r["dataset"] == "TCGA"]),
    group("TRACERx", [r for r in real if r["dataset"] == "TRACERx"]),
]


def overall(bars):
    lin, n = sum(b["lin"] for b in bars), sum(b["n"] for b in bars)
    return round(100 * lin / n), lin, n


LIN, MIX, BR = "c5", "unphased", "c3"
W, H = 1200, 505
s = S("sweep-vs-real", W, H)

# legend strip: linear icon | mixed icon | branch icon -------------------------------------------------------
MR, SR = 15, 11


def mrca(x, y):
    s.circle(x, y, MR, "on", "ink", 3)


def sub(x, y, col):
    s.circle(x, y, SR, col, None, op=0.25)
    s.circle(x, y, SR, None, col, 3.5)


def link(p, rp, q, rq, col):
    dx, dy = q[0] - p[0], q[1] - p[1]
    d = math.hypot(dx, dy)
    ux, uy = dx / d, dy / d
    s.arrow(p[0] + ux * (rp + 3), p[1] + uy * (rp + 3), q[0] - ux * (rq + 5), q[1] - uy * (rq + 5),
            c=col, sw=3, head=9)


s.rect(0, 0, W, 64, "panel", r=10)
# linear key
KX = 110
s.rect(KX - 26, 10, 44, 44, LIN, None, r=6)
m, a, b = (KX + 52, 32), (KX + 112, 32), (KX + 170, 32)
link(m, MR, a, SR, LIN); link(a, SR, b, SR, LIN)
mrca(*m); sub(*a, "c1"); sub(*b, "c2")
# mixed key: branch first, then linear
QX = 420
s.rect(QX - 22, 10, 44, 44, MIX, None, r=6)
m, a, b, c = (QX + 56, 32), (QX + 120, 19), (QX + 120, 45), (QX + 180, 45)
link(m, MR, a, SR, MIX); link(m, MR, b, SR, MIX); link(b, SR, c, SR, MIX)
mrca(*m); sub(*a, "c1"); sub(*b, "c2"); sub(*c, "c6")
# branch key
BX = 730
s.rect(BX - 22, 10, 44, 44, BR, None, r=6)
m, a, b = (BX + 56, 32), (BX + 126, 19), (BX + 126, 45)
link(m, MR, a, SR, BR); link(m, MR, b, SR, BR)
mrca(*m); sub(*a, "c1"); sub(*b, "c2")

# bars ---------------------------------------------------------------------------------------------------------
STEP, BW, GG = 150, 104, 70
Y_HEAD, Y_TOP, Y_BOT = 112, 132, 372
Y_PCT, Y_RNG, Y_N, Y_AX = 410, 442, 450, 482
BH = Y_BOT - Y_TOP

x = (W - (STEP * sum(len(b) for _, b in GROUPS) + GG * (len(GROUPS) - 1))) / 2
for gi, (name, bars) in enumerate(GROUPS):
    gw = STEP * len(bars)
    if gi:
        s.line(x - GG / 2, Y_HEAD - 26, x - GG / 2, Y_N + 6, "line", 2)
    s.text(x + gw / 2, Y_HEAD, name, "h", "middle", "ink")
    for i, bar in enumerate(bars):
        cx = x + STEP * i + STEP / 2
        bx = cx - BW / 2
        hl = BH * bar["lin"] / bar["n"]
        hm = BH * bar["mix"] / bar["n"]
        hb = BH - hl - hm
        s.rect(bx, Y_TOP, BW, hb, BR, None, r=0)
        if hm:
            s.rect(bx, Y_TOP + hb, BW, hm, MIX, None, r=0)
            s.line(bx, Y_TOP + hb, bx + BW, Y_TOP + hb, "on", 3)
            if hm >= 34:
                s.text(cx, Y_TOP + hb + hm / 2 + 8, f"{round(100 * bar['mix'] / bar['n'])}%", "h", "middle", "on")
        if hb >= 34:
            s.text(cx, Y_TOP + hb / 2 + 8, f"{round(100 * bar['br'] / bar['n'])}%", "h", "middle", "on")
        s.rect(bx, Y_BOT - hl, BW, hl, LIN, None, r=0)
        s.line(bx, Y_BOT - hl, bx + BW, Y_BOT - hl, "on", 3)
        s.text(cx, Y_PCT, f"{round(100 * bar['lin'] / bar['n'])}%", "big", "middle", LIN)
        s.text(cx, Y_RNG, bar["rng"], "s", "middle", "ink")
    x += gw + GG
s.text(W / 2, Y_AX, "truncal 比例", "h", "middle", "ink")

tc = overall(GROUPS[0][1])
tr = overall(GROUPS[1][1])
tcp = [round(100 * b["lin"] / b["n"]) for b in GROUPS[0][1]]
TITLE = "真實資料（≥3 個 clone）：各 truncal 區間直線樹都少"
pc = lambda b, k: round(100 * b[k] / b["n"])
NOTES = ("不分 clone 數，看 3 個以上 clone 的所有樹。藍色直線、灰色是同時有分支和直線的混合樹、黃色分支。"
         f"直線樹在每個 truncal 區間都只有約 {min(tcp)}–{max(tcp)}%（TCGA），TRACERx 更少。"
         f"TCGA 的分支比例從 {pc(GROUPS[0][1][0], 'br')}% 到 {pc(GROUPS[0][1][2], 'br')}%，高 truncal 段分支略多；"
         f"TRACERx 從 {pc(GROUPS[1][1][0], 'br')}% 到 {pc(GROUPS[1][1][2], 'br')}%，方向相反。兩份資料沒有一致方向。"
         "真實資料是重建的樹，沒有真值；這頁合併所有癌別和 clone 數，分層檢定見 lab_report。這是我們的再分析。")
print("notes chars:", len(NOTES))
write_page("sweep-vs-real", page("sweep-vs-real", TITLE, s, notes=NOTES))
