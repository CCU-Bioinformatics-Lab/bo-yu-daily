"""Page 9 (pairs-result): read pairs under ONE clustering (user 2026-12-15: 「hp, read_pair, hp+read_pair 都在統一分群下的統計量，
還有 read_pair 和 hp+read_pair 各自重建回甚麼類別的樹」; sketch approved 2026-12-15). Pure picture.

Numbers only from lab_report/haploclone_reconstruction/2026-12-15_pairs_only/ (summary_p9.txt; run_fixed.sh, score_p9.py):
same 50 trees as page 6, haploclone seed 1, every arm given the same HP pre-clustering (-c). Tree evidence:
HP = haplotype counts (hp_counts.py), read pair = --pairs --pair-weight 100, HP + read pair = haplotype counts + --pairs (weight 1).
exact 18 / 26 / 26; siblings drawn as parent-child 13 / 6 / 7; parent-child drawn as siblings 2 / 0 / 0;
clustering wrong (merged or misassigned) 17 / 18 / 17. Paired: read pair vs HP 9:1 p 0.021; HP + read pair vs HP 8:0 p 0.0078;
HP + read pair vs read pair 1:1. Earlier versions (HP clustering + total-VAF tree 19 -> + pairs 28; 3-seed majority 18 -> 25)
are superseded.
"""
import math

import slidekit
from slidekit import S, page, write_page, tag

W, H = 1200, 550
s = S("pairs-result", W, H + 48)  # +48: fixed-parameter line, as page 5


def half(x, y, r, left, right, sw=2.5):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def node(x, y, r, col):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    else:
        s.circle(x, y, r, col, "on", 2)


def edge(a, b, ra, rb=None, sw=3.5):
    rb = ra if rb is None else rb
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * ra, a[1] + dy / d * ra, b[0] - dx / d * rb, b[1] - dy / d * rb, "line2", sw)


def branch_tree(x, y, r=17, gap=62, dy=42, r3=None, sw=3.5):
    r3 = r if r3 is None else r3
    n, c1, c2, c3 = (x, y), (x + gap, y), (x + 2 * gap, y - dy), (x + 2 * gap, y + dy)
    edge(n, c1, r, sw=sw)
    edge(c1, c2, r, sw=sw)
    edge(c1, c3, r, r3, sw=sw)
    for p, c, rr in [(n, "normal", r), (c1, "c1", r), (c2, "c2", r), (c3, "c3", r3)]:
        node(*p, rr, c)


def chain(x, y, cols, r=17, gap=56, sw=3.5):
    pts = [(x + i * gap, y) for i in range(len(cols))]
    for a, b in zip(pts, pts[1:]):
        edge(a, b, r, sw=sw)
    for p, c in zip(pts, cols):
        node(*p, r, c)
    return pts


def change(x, y, old, new, total, new_col="hp1"):
    """「3 → 10（共 25）」: old muted, new bold in colour."""
    s.text(x, y, old, "h", "end", "mute")
    s.arrow(x + 10, y - 8, x + 46, y - 8, None, "ink2", 2.5, head=8)
    s.text(x + 56, y, new, "big", "start", new_col)
    nw = slidekit.lib.width(new, slidekit.SIZES["big"])
    s.text(x + 62 + nw, y, f"（共 {total}）", "b", "start", "ink2")


# ---------------- one bar chart (right table 重建成什麼樹 removed, user comment 2026-12-19) ----------------
s.rect(0, 0, W, H, "panel", r=14)
X0, X1, Y0, YT = 130, 1130, 440, 90          # axis origin, right end, top of axis (= 50 trees)
sc = (Y0 - YT) / 50
s.text(60, 50, "整棵樹全對（棵，直線 25＋分支 25）", "h", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, X1, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, X1, Y0, "ink2", 2.5)
# two bars (user 2026-12-19: 「改成兩根」): HP clustering with HP tree step vs HP clustering with read-pair tree step (arms HP and read pair of summary_p9)
bars = [("HP 分群", 18, "hp1l", "ink2"), ("HP 分群＋read_pair 排樹", 26, "hp1", "hp1")]
BWID = 190
for i, (lab, v, fill, tc) in enumerate(bars):
    cx = X0 + 210 + i * 400
    s.rect(cx - BWID / 2, Y0 - v * sc, BWID, v * sc, fill, r=4)
    s.text(cx, Y0 - v * sc - 14, str(v), "big", "middle", tc)
    s.text(cx, Y0 + 46, lab, "h", "middle", tc)
# person with a speech bubble above the HP＋read pair bar (user comment 2026-12-19)
BX, BY, BW, BH = 600, 100, 410, 92
s.poly([(BX + BW - 4, BY + 40), (BX + BW + 34, BY + 58), (BX + BW - 4, BY + 68)], "on", "hp1", 2.5)
s.rect(BX, BY, BW, BH, "on", "hp1", r=16, sw=2.5)
s.line(BX + BW, BY + 43, BX + BW, BY + 66, "on", 5)      # open the bubble towards the tail
s.text(BX + BW / 2, BY + 39, "還有 24 棵沒對，18 棵錯在分群", "b", "middle", "ink")
s.text(BX + BW / 2, BY + 71, "read pair 也能幫忙分群嗎？", "b", "middle", "mut")
s.person(1082, 108, 120, "panel3", "line2")
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 560, 50, "模擬結果，50 棵", "real")
s.text(W / 2, H + 36, "兩組用同一份 HP 分群，只換排樹的資訊；3 個 clone、1000 個 SNV、purity 1.0、40×、無定序錯誤；讀長 20 kb、每 Mb 5 個 SNV",
       "s", "middle", "ink2")

NOTES = ("這頁是上星期的結果，看整棵演化樹有沒有重建對。一共 50 棵模擬樹，直線和分支各 25 棵；讀長 20 kb、每 Mb 5 個 SNV，沒有定序錯誤。"
         "兩組的分群完全一樣，都用 HP 分群，只換排樹用的資訊。"
         "左邊排樹也用 HP，整棵全對 18 棵；右邊排樹改用讀數配對，增加到 26 棵，多對 9 棵、少對 1 棵，p 值 0.02，所以讀數配對是有效果的。"
         "主要差在兄弟：只用 HP 有 13 棵把兄弟排成父子，改用讀數配對降到 6 棵。"
         "右邊還有 24 棵沒對，其中 18 棵是分群就錯了，排樹用什麼都救不回來。"
         "所以這週的問題是：讀數配對能不能也幫忙分群？")

write_page("pairs-result", page("pairs-result", "讀數配對：重建結果", s, notes=NOTES))
