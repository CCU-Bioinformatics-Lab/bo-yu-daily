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


# ---------------- left: bar chart ----------------
s.rect(0, 0, 570, H, "panel", r=14)
X0, Y0, YT = 100, 440, 90          # axis origin, top of axis (= 50 trees)
sc = (Y0 - YT) / 50
s.text(40, 52, "整棵樹全對（棵，直線 25＋分支 25）", "b", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, 545, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, 545, Y0, "ink2", 2.5)
bars = [("HP", 18, "hp1l", "ink2"), ("read pair", 26, "hp1", "hp1"), ("HP＋read pair", 26, "hp1", "hp1")]
BWID = 80
for i, (lab, v, fill, tc) in enumerate(bars):
    cx = X0 + 80 + i * 145
    s.rect(cx - BWID / 2, Y0 - v * sc, BWID, v * sc, fill, r=3)
    s.text(cx, Y0 - v * sc - 12, str(v), "big", "middle", tc)
    s.text(cx, Y0 + 34, lab, "s", "middle", tc)
tw = slidekit.lib.width("模擬結果，50 棵", slidekit.SIZES["s"]) + 24
tag(s, 285 - tw / 2, 522, "模擬結果，50 棵", "real")
s.text(W / 2, H + 36, "三組用同一份 HP 預先分群，只換排樹的資訊；3 個 clone、1000 個 SNV、purity 1.0、40×、無定序錯誤；讀長 20 kb、每 Mb 5 個 SNV",
       "s", "middle", "ink2")

# ---------------- right: what each arm rebuilds ----------------
s.rect(600, 0, 600, H, "panel", r=14)
s.text(630, 44, "重建成什麼樹（棵）", "b", "start", "ink")
CX = [905, 1005, 1118]
for x, lab in zip(CX, ["HP", "read pair", "HP＋read pair"]):
    s.text(x, 96, lab, "s", "middle", "ink2")
s.line(625, 114, 1180, 114, "line", 1.5)
RY = [170, 270, 370, 470]
R, G = 10, 26
rows = [("整棵全對", None, [18, 26, 26]), ("兄弟被排成父子", "sib", [13, 6, 7]),
        ("父子被排成兄弟", "pc", [2, 0, 0]), ("分群錯", "merge", [17, 18, 17])]
for y, (lab, icon, vals) in zip(RY, rows):
    if icon == "sib":      # true branching drawn as a chain
        chain(640, y, ["normal", "c1", "c2", "c3"], r=R, gap=G, sw=3)
    elif icon == "pc":     # true chain drawn as branching
        branch_tree(640, y, r=R, gap=G + 4, dy=16, sw=3)
    elif icon == "merge":
        node(640, y, R, "normal"); edge((640, y), (672, y), R, 13, sw=3); half(672, y, 13, "c2", "c3")
    tx = 640 if icon is None else 735
    s.text(tx, y + 7, lab, "b", "start", "ink")
    if icon == "merge":
        s.text(tx, y + 34, "三組共用同一份分群", "s", "start", "mute")
    for x, v in zip(CX, vals):
        s.text(x, y + 10, str(v), "big", "middle", "hp1" if (icon is None and v == max(vals)) else "ink2")
    if y != RY[-1]:
        s.line(625, y + 50, 1180, y + 50, "line", 1)

NOTES = ("這頁加上讀數配對。同樣是第 10 頁那 50 棵模擬樹、同樣固定參數，多了讀長 20 kb、每 Mb 5 個 SNV，每棵樹大約 52 組配對。"
         "三組都先用同一份 HP 預先分群，分群完全相同，只換排樹用的資訊：HP 是用每個 SNV 那條 HP 上的讀數排樹，"
         "read pair 是幾乎只靠同一條 read 上兩個 SNV 的組合排樹，HP 加 read pair 是兩者一起。"
         "左邊整棵樹全對：HP 18 棵，read pair 26 棵，HP 加 read pair 也是 26 棵。read pair 比 HP 多對 9 棵、少對 1 棵，p 值 0.02；"
         "HP 加 read pair 和只用 read pair 一樣，表示排樹時 HP 沒有額外貢獻，HP 的用處在分群。"
         "右邊看每組重建成什麼樹：只用 HP，有 13 棵兄弟被排成父子；加了 read pair 降到 6、7 棵，父子被排成兄弟的 2 棵也沒了。"
         "分群錯的 17 棵三組都一樣，因為分群是共用的，排樹用什麼都救不回來。")

write_page("pairs-result", page("pairs-result", "讀數配對：重建結果", s, notes=NOTES))
