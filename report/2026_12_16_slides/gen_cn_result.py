"""Page 10 (cn-result): HP and read pairs re-tested in copy-number regions (BRIEF 第 10 頁 cn-result, user 2026-12-12). Pure picture.

Numbers only from lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn/ (README, summary.txt, why_hp.txt):
same 50 trees (25 linear + 25 branching), truncal CN events gain 50%, loss 30%; exact trees of 50:
1+1 nohp 4 / hp 19 / hpp 28; copy number 5 / 14 / 24 (hp vs nohp 12:3 p 0.035; hpp vs hp 10:0 p 0.002);
copy number by shape: branching 4 -> 2 -> 10, linear 1 -> 12 -> 14 (of 25 each);
misassigned SNVs in gained own-HP segments 509 of 724 = 70%, all SNVs 3291 of 7000 = 47%.
Layout copies gen_pairs_result.py (page 9); gain cell copies gen_body_events.py (extra HP1 bar).
"""
import math

import slidekit
from slidekit import S, page, write_page, tag

W, H = 1200, 550
s = S("cn-result", W, H + 72)  # +72: fixed-parameter line (two lines; one does not fit at "s")

COLS = [("不給 HP", "panel3", "ink2"), ("給 HP", "hp1l", "ink2"), ("＋讀數配對", "hp1", "hp1")]


def node(x, y, r, col):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    else:
        s.circle(x, y, r, col, "on", 2)


def edge(a, b, r, sw=3.5):
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * r, a[1] + dy / d * r, b[0] - dx / d * r, b[1] - dy / d * r, "line2", sw)


def branch_tree(x, y, r=17, gap=56, dy=42):
    n, c1, c2, c3 = (x, y), (x + gap, y), (x + 2 * gap, y - dy), (x + 2 * gap, y + dy)
    for a, b in [(n, c1), (c1, c2), (c1, c3)]:
        edge(a, b, r)
    for p, c in [(n, "normal"), (c1, "c1"), (c2, "c2"), (c3, "c3")]:
        node(*p, r, c)


def linear_tree(x, y, r=17, gap=50):
    pts = [(x + i * gap, y) for i in range(4)]
    for a, b in zip(pts, pts[1:]):
        edge(a, b, r)
    for p, c in zip(pts, ["normal", "c1", "c2", "c3"]):
        node(*p, r, c)


def change3(x, y, vals, total):
    """「4 → 2 → 10（共 25）」: first two muted, last bold blue (as page 9's change())."""
    a, b, c = vals
    s.text(x, y, a, "h", "end", "mute")
    s.arrow(x + 10, y - 8, x + 42, y - 8, None, "ink2", 2.5, head=8)
    s.text(x + 66, y, b, "h", "middle", "ink2")
    s.arrow(x + 90, y - 8, x + 122, y - 8, None, "ink2", 2.5, head=8)
    s.text(x + 132, y, c, "big", "start", "hp1")
    cw = slidekit.lib.width(c, slidekit.SIZES["big"])
    s.text(x + 138 + cw, y, f"（共 {total}）", "b", "start", "ink2")


# ---------------- left: grouped bar chart ----------------
s.rect(0, 0, 570, H, "panel", r=14)
X0, Y0, YT = 100, 400, 90          # axis origin, top of axis (= 50 trees)
sc = (Y0 - YT) / 50
s.text(40, 52, "整棵樹全對（棵，直線 25＋分支 25）", "b", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, 545, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, 545, Y0, "ink2", 2.5)
GROUPS = [("1+1", [4, 19, 28], 212), ("拷貝數", [5, 14, 24], 435)]
BW, BG = 56, 66
for gname, vals, gx in GROUPS:
    if gname == "拷貝數":
        s.rect(gx - 1.5 * BG - 12, YT - 6, 3 * BG + 24, Y0 - YT + 6, "hl", r=8)
    for i, (v, (_, fill, tc)) in enumerate(zip(vals, COLS)):
        cx = gx + (i - 1) * BG
        s.rect(cx - BW / 2, Y0 - v * sc, BW, v * sc, fill, r=3)
        s.text(cx, Y0 - v * sc - 10, str(v), "h", "middle", tc)
    s.text(gx, Y0 + 34, gname, "h", "middle", "ink")
# legend
lx = 62
for lab, fill, _ in COLS:
    s.rect(lx, 461, 22, 18, fill, r=3)
    s.text(lx + 30, 477, lab, "s", "start", "ink2")
    lx += 52 + slidekit.lib.width(lab, slidekit.SIZES["s"]) + 24
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 285 - tw / 2, 524, "模擬結果，50 棵", "real")
s.text(W / 2, H + 32, "固定參數：3 個 clone、1000 個 SNV、purity 1.0、深度 40×、沒有定序錯誤；",
       "s", "middle", "ink2")
s.text(W / 2, H + 60, "主幹拷貝數事件 gain 50%、loss 30%；讀長 20 kb、每 Mb 5 個 SNV",
       "s", "middle", "ink2")

# ---------------- right top: copy number, by true shape ----------------
s.rect(600, 0, 600, 258, "panel", r=14)
s.text(630, 38, "拷貝數：依真值樹形", "b", "start", "ink2")
branch_tree(640, 115)
s.text(822, 122, "分支樹", "b", "start", "ink")
change3(925, 124, ("4", "2", "10"), 25)
linear_tree(640, 212)
s.text(820, 219, "直線樹", "b", "start", "ink")
change3(925, 221, ("1", "12", "14"), 25)

# ---------------- right bottom: why HP drops ----------------
s.rect(600, 278, 600, 272, "panel", r=14)
s.text(630, 316, "給 HP 掉分原因", "b", "start", "ink2")
RW, RH, RR = 64, 10, 50


def gain_cell(cx, cy, both):
    """Cell after a gain: HP1, HP1 (extra copy), HP2 (ICONS gain as page 4). SNV star on one or both HP1 copies."""
    s.circle(cx, cy, RR, "on", "c1", 3.5)
    for i, col in enumerate(["hp1", "hp1", "hp2"]):
        y = cy + (i - 1) * 25
        s.bar(cx - RW / 2, y, RW, col, RH)
        if col == "hp1" and (both or i == 0):
            s.star(cx - RW / 2 + RW * .4, y, 8, "mut")


CY = 392
for cx, both, lab, vaf in [(680, False, "1 份帶 SNV", "VAF 低"), (810, True, "2 份帶 SNV", "VAF 高")]:
    gain_cell(cx, CY, both)
    s.text(cx, CY + RR + 30, lab, "s", "middle", "ink")
    s.text(cx, CY + RR + 58, vaf, "s", "middle", "mut")
s.text(745, CY + 8, "vs", "s", "middle", "mute")
s.arrow(880, CY, 912, CY, None, "ink2", 3, head=10)
# right: share of SNVs in gained segments
s.text(930, 350, "在 gain 片段的比例", "s", "start", "ink2")
BX, BWMAX = 930, 160
for y, lab, frac, col, tc in [(400, "分錯的 SNV", .70, "mut", "mut"), (470, "全部 SNV", .47, "panel3", "ink2")]:
    s.text(BX, y - 14, lab, "s", "start", "ink")
    s.rect(BX, y - 4, BWMAX, 22, "on", "line", r=3, sw=1.5)
    s.rect(BX, y - 4, BWMAX * frac, 22, col, r=3)
    s.text(BX + BWMAX + 10, y + 16, f"{round(frac * 100)}%", "h", "start", tc)

NOTES = ("這頁把同樣 50 棵樹放進拷貝數區域重測：在主幹加拷貝數事件，gain 50%、loss 30%，其他參數不變。"
         "左邊整棵樹全對：1+1 的時候不給 HP 4 棵、給 HP 19 棵、再加讀數配對 28 棵；拷貝數區域是 5、14、24 棵。"
         "HP 還是有用，p 值 0.035，但效果比 1+1 小；讀數配對也還有用，p 值 0.002，右上看分支樹從 2 棵變 10 棵。"
         "右下是給 HP 為什麼掉分：分錯群的 SNV 有 70% 在 gain 的片段裡，全部 SNV 只有 47%。"
         "突變在 gain 之前或之後，會在 2 份或 1 份拷貝上，VAF 換算 CCF 時份數猜錯，就分到錯的群。")

write_page("cn-result", page("cn-result", "拷貝數區域：重建結果", s, notes=NOTES))
