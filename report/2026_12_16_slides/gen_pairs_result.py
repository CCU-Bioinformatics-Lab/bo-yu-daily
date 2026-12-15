"""Page 9 (pairs-result): read-pair reconstruction result (BRIEF 第 8 頁, user 2026-12-12「開始檢查讀數配對」). Pure picture.

Numbers only from lab_report/haploclone_reconstruction/2026-12-12d_feature_eval_pairs/ (README, summary.txt):
same 50 trees as page 6. 2026-12-15 (user: 統一第 6、9 頁, all seed 1): numbers below are haploclone seed 1 again.
Superseded 2026-12-13 version (user: 改成 25): 3-seed majority for both arms (HP seeds 2, 3 rerun in
feature_eval_20261212_data/hp_seeds_20261213; HP+pairs majority from autoexp/20261212b m1/score.txt): exact hp 18 -> hpp 25 (7:0, p 0.016);
linear 17 -> 18, branching 1 -> 7; HP-majority problem trees (same rule as hp_failures.py): siblings 4 of 11, close CCF 0 of 4, tiny 2 of 15.
Seed-1 numbers used now: exact hp 19 -> hpp 28 of 50 (9:0, p 0.0039); linear 16 -> 18 of 25; branching 3 -> 10 of 25;
page-6 problem trees rescued: siblings look nested 4 of 10, close parent-child CCF 0 of 4, tiny clone 3 of 14;
pairs per tree median 52; one-to-one clustering 33 -> 33; branching still wrong 15 = 10 clustering wrong + 5 shape (2 with 0 sibling pairs).
Layout copies gen_hp_result.py (page 5); problem-row icons copy gen_hp_gaps.py (page 6), drawn smaller.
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


# ---------------- left: bar chart (as page 5) ----------------
s.rect(0, 0, 570, H, "panel", r=14)
X0, Y0, YT = 120, 440, 90          # axis origin, top of axis (= 50 trees)
sc = (Y0 - YT) / 50
s.text(40, 52, "整棵樹全對（棵，直線 25＋分支 25）", "b", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, 540, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, 540, Y0, "ink2", 2.5)
bars = [("給 HP", 19, "hp1l", "ink2"), ("給 HP＋讀數配對", 28, "hp1", "hp1")]
BWID = 90
for i, (lab, v, fill, tc) in enumerate(bars):
    cx = X0 + 115 + i * 200
    if i == 1:
        s.rect(cx - BWID / 2 - 14, YT - 6, BWID + 28, Y0 - YT + 6, "hl", r=8)
    s.rect(cx - BWID / 2, Y0 - v * sc, BWID, v * sc, fill, r=3)
    s.text(cx, Y0 - v * sc - 12, str(v), "big", "middle", tc)
    s.text(cx, Y0 + 34, lab, "b", "middle", tc)
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 285 - tw / 2, 522, "模擬結果，50 棵", "real")
s.text(W / 2, H + 36, "固定參數：3 個 clone、1000 個 SNV、purity 1.0、40×、無拷貝數事件、無定序錯誤；讀長 20 kb、每 Mb 5 個 SNV",
       "s", "middle", "ink2")  # "s": the longer line does not fit at "b"

# ---------------- right top: by true shape ----------------
s.rect(600, 0, 600, 258, "panel", r=14)
s.text(630, 38, "依真值樹形", "b", "start", "ink2")
branch_tree(640, 115, gap=56)
s.text(822, 122, "分支樹", "b", "start", "ink")
change(966, 124, "3", "10", 25)
chain(640, 212, ["normal", "c1", "c2", "c3"], gap=50)
s.text(820, 219, "直線樹", "b", "start", "ink")
change(966, 221, "16", "18", 25)

# ---------------- right bottom: page-6 problem trees rescued ----------------
s.rect(600, 278, 600, 272, "panel", r=14)
s.text(630, 316, "第 7 頁的問題救回", "b", "start", "ink2")
RY = [372, 440, 508]
R, G = 11, 34
# row 1: siblings (branching tree)
branch_tree(640, RY[0], r=R, gap=G, dy=20, sw=3)
s.text(775, RY[0] + 7, "兄弟被排成父子", "s", "start", "ink")
# row 2: linear chain, last two close CCF
pts = chain(640, RY[1], ["normal", "c1", "c2", "c3"], r=R, gap=G - 2, sw=3)
(c2x, c2y), (c3x, _) = pts[2], pts[3]
s.path(f"M{c2x},{c2y - 13} Q{(c2x + c3x) / 2},{c2y - 30} {c3x},{c2y - 13}", "mut", 2.5, dash=True)
s.text(775, RY[1] + 7, "父子 CCF 太接近", "s", "start", "ink")
# row 3: tiny clone
branch_tree(640, RY[2], r=R, gap=G, dy=20, r3=5, sw=3)
s.text(775, RY[2] + 7, "少量突變的 subclone", "s", "start", "ink")
for y, (n, tot, col) in zip(RY, [("4", 10, "hp1"), ("0", 4, "mute"), ("3", 14, "hp1")]):
    s.text(1090, y + 9, n, "big", "end", col)
    s.text(1096, y + 8, f"（共 {tot}）", "b", "start", "ink2")

NOTES = ("這頁加上讀數配對，第 6 頁那 50 棵模擬樹、同樣固定參數，"
         "多了讀長 20 kb、每 Mb 5 個 SNV，每棵樹大約 52 組配對。"
         "左邊整棵樹全對：只給 HP 19 棵，加上配對 28 棵，9 棵變對、沒有一棵變差，p 值 0.004。"
         "右上：分支樹從 3 棵到 10 棵，直線樹 16 到 18。"
         "右下是第 7 頁三種問題：兄弟被排成父子救回 4 棵，少量突變的 subclone 3 棵，父子 CCF 太接近一棵都沒有，"
         "因為配對只修樹形、不修分群。")

write_page("pairs-result", page("pairs-result", "讀數配對：重建結果", s, notes=NOTES))
