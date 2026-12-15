"""Page 5 (hp-result): HP phasing reconstruction result (BRIEF 第 5 頁, user 2026-12-12). Pure picture.

Numbers only from lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/ (README, summary.txt, failtypes.txt):
balanced set (25 linear + 25 branching): exact 4 / 19 of 50 (nohp / hp).
2026-12-15 (user: 「第六頁的 hp 改成 18 棵」): HP arm = HP pre-clustering + tree from HP (haplotype counts), as page 9:
exact 18 (linear 16, branching 2), branching wrong 23 = 13 shape (siblings drawn as parent-child) + 10 clustering;
source lab_report/haploclone_reconstruction/2026-12-15_pairs_only/summary_p9.txt. Old numbers: nohp failures: K fewer 38 of 46; hp linear 16 of 25, branching 3 of 25;
hp tree shape: branching 2 of 18 correct, linear 21 of 32 correct.
Left: bar chart. Right top: nohp failure type (3 clones -> 2, merged node = half-and-half circle, ICONS.md).
Right bottom: hp by true shape (branching vs linear tree) -> ② read pairs.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 550
s = S("hp-result", W, H + 48)  # +48: fixed-parameter line (user comment 2026-12-12)


def half(x, y, r, left, right, sw=3):
    """Merged node (ICONS 兩群被併成一群): left half one clone colour, right half the other."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def node(x, y, r, col):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    else:
        s.circle(x, y, r, col, "on", 2)


def edge(a, b, r):
    import math
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * r, a[1] + dy / d * r, b[0] - dx / d * r, b[1] - dy / d * r, "line2", 3.5)


def branch_tree(x, y, r=17, gap=62):
    n, c1, c2, c3 = (x, y), (x + gap, y), (x + 2 * gap, y - 42), (x + 2 * gap, y + 42)
    for a, b in [(n, c1), (c1, c2), (c1, c3)]:
        edge(a, b, r)
    for p, c in [(n, "normal"), (c1, "c1"), (c2, "c2"), (c3, "c3")]:
        node(*p, r, c)


def linear_tree(x, y, r=17, gap=56):
    pts = [(x + i * gap, y) for i in range(4)]
    for a, b in zip(pts, pts[1:]):
        edge(a, b, r)
    for p, c in zip(pts, ["normal", "c1", "c2", "c3"]):
        node(*p, r, c)


# ---------------- left: bar chart ----------------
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
# user 2026-12-12: A1 removed (later experiments all use pre-clustering)
bars = [("不給 HP", 4, "panel3", "ink2"), ("給 HP", 18, "hp1", "hp1")]  # balanced set 25 linear + 25 branching (user 2026-12-12)
BWID = 90
for i, (lab, v, fill, tc) in enumerate(bars):
    cx = X0 + 115 + i * 200
    if lab == "給 HP":
        s.rect(cx - BWID / 2 - 14, YT - 6, BWID + 28, Y0 - YT + 6, "hl", r=8)
    s.rect(cx - BWID / 2, Y0 - v * sc, BWID, v * sc, fill, r=3)
    s.text(cx, Y0 - v * sc - 12, str(v), "big", "middle", tc)
    s.text(cx, Y0 + 34, lab, "b", "middle", tc)
import slidekit
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 285 - tw / 2, 522, "模擬結果，50 棵", "real")
s.text(W / 2, H + 36, "固定參數：3 個 clone、1000 個 SNV、purity 1.0、深度 40×、沒有拷貝數事件、沒有定序錯誤", "b", "middle", "ink2")

# ---------------- right top: without HP, by true shape (user 2026-12-12: same layout as the HP panel) ----------------
s.rect(600, 0, 600, 258, "panel", r=14)
s.text(630, 38, "不給 HP：依真值樹形", "b", "start", "ink2")
branch_tree(640, 115, gap=56)
s.text(822, 122, "分支樹", "b", "start", "ink")
s.text(950, 122, "3（共 25）", "h", "middle", "mut")
linear_tree(640, 212, gap=50)
s.text(820, 219, "直線樹", "b", "start", "ink")
s.text(950, 219, "1（共 25）", "h", "middle", "mut")

# ---------------- right bottom: with HP, by true shape ----------------
s.rect(600, 278, 600, 272, "panel", r=14)
s.text(630, 316, "給 HP：依真值樹形", "b", "start", "ink2")
# branching (true shape), wrong in most trees
branch_tree(640, 395, gap=56)
s.text(822, 402, "分支樹", "b", "start", "ink")
s.text(950, 402, "2（共 25）", "h", "middle", "mut")
# linear (true shape), mostly right
linear_tree(640, 498, gap=50)
s.text(820, 505, "直線樹", "b", "start", "ink")
s.text(950, 505, "16（共 25）", "h", "middle", "stok")
# (② read-pairs pointer removed, user comment 2026-12-12)

NOTES = ("這頁是 HP 分相的重建結果，是模擬資料。diplosim 參數固定：3 個 clone、1000 個 SNV、purity 1、深度 40×、讀數沒有加定序錯誤，"
         "樹形平衡：直線樹 25 棵、分支樹 25 棵，CCF 不設限。每棵都丟給 haploclone 重建。左邊看整棵樹全對：不給 HP 只有 4 棵，給 HP 有 18 棵，"
         "所以 HP 有用，留下來。給 HP 這組先用 HP 做 haploclone 的預先分群，再用每個 SNV 那條 HP 上的讀數排樹；"
         "沒有 HP 就做不了預先分群，所以分群和排樹兩個效果分不開。"
         "右上是不給 HP 依真值樹形分開看：分支樹 25 棵對 3 棵，直線樹 25 棵只對 1 棵；做錯的多半是把兩個 clone 併成一個，三群變兩群。"
         "右下是給 HP 之後還錯在哪：直線樹 25 棵對了 16 棵，但分支樹 25 棵只對 2 棵，比不給 HP 還少一棵；"
         "錯的 23 棵裡有 13 棵分群已經對了，只是兩個 subclone 被排成上下。兄弟還是上下分不出來。")

write_page("hp-result", page("hp-result", "HP 分相：重建結果", s, notes=NOTES))
