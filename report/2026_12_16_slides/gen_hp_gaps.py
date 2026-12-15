"""12-16 deck page 6 (hp-gaps): the 31 trees HP still gets wrong, by cause, and which feature could help (BRIEF 第 6 頁).

Numbers only from lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/ (README 「給 HP 仍分不好的 31 棵」,
hp_failures.txt): 31 of 50 wrong with HP; siblings look nested 10, close parent-child CCF (gap < 0.1) 4,
tiny clone (CCF < 0.05 or < 30 SNV) 14, other 3. 2026-12-15 (HP arm = HP clustering + tree from HP, page 6 = 18 right):
32 wrong; siblings 11, close CCF 4, tiny 14, other 3 (lab_report/haploclone_reconstruction/2026-12-15_pairs_only/hp_failures_fhp.txt).
CCF labels (user comment 2026-12-13): true CCFs of seed 12 (siblings 0.42 + 0.33) and seed 24 (parent 0.94, child 0.92),
from feature_eval_20261212_data/hp/s{12,24}/in/truth_tree.tsv.
Each row: true tree -> reconstructed tree, count, arrow to the feature (② read pairs, or grey deeper sequencing).
Tree drawing and colours as gen_hp_result.py; read glyphs as gen_read_pairs.py. Pure picture.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 545
s = S("hp-gaps", W, H)


# ---- helpers (same look as gen_hp_result.py / gen_read_pairs.py) ----
def node(x, y, r, col):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    else:
        s.circle(x, y, r, col, "on", 2)


def half(x, y, r, left, right, sw=3):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def edge(a, b, ra, rb=None):
    rb = ra if rb is None else rb
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * ra, a[1] + dy / d * ra, b[0] - dx / d * rb, b[1] - dy / d * rb, "line2", 3.5)


def branch_tree(x, y, r=15, gap=48, dy=34, r3=None):
    r3 = r if r3 is None else r3
    n, c1, c2, c3 = (x, y), (x + gap, y), (x + 2 * gap, y - dy), (x + 2 * gap, y + dy)
    edge(n, c1, r)
    edge(c1, c2, r)
    edge(c1, c3, r, r3)
    for p, c, rr in [(n, "normal", r), (c1, "c1", r), (c2, "c2", r), (c3, "c3", r3)]:
        node(*p, rr, c)
    return c2, c3


def chain(x, y, cols, r=15, gap=44):
    pts = [(x + i * gap, y) for i in range(len(cols))]
    for a, b in zip(pts, pts[1:]):
        edge(a, b, r)
    for p, c in zip(pts, cols):
        if isinstance(c, tuple):
            half(*p, r, *c)
        else:
            node(*p, r, c)
    return pts


def site(x, y, on, r=6):
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2.5)


def glyph(x, y, p, r=6, gap=22):
    s.line(x - 11, y, x + gap + 11, y, "ink", 2.5)
    site(x, y, p[0] == "1", r)
    site(x + gap, y, p[1] == "1", r)


def badge2(x, y):
    """Small circled ② like the corner badge (#2C5F9E)."""
    s.circle(x, y, 17, "on", "hp1", 2.5)
    s.text(x, y + 8, "2", "h", "middle", "hp1")


# ---- header ----
s.text(20, 34, "給 HP 仍分不好：32 棵（共 50）", "h", "start", "ink")
s.text(298, 76, "真值", "b", "middle", "ink2")
s.text(676, 76, "重建", "b", "middle", "ink2")
# legend for the read glyph (alt / ref)
s.circle(1010, 28, 7, "mut"); s.text(1024, 35, "alt", "b", "start", "ink")
s.circle(1092, 28, 6, "on", "mut", 2.5); s.text(1106, 35, "ref", "b", "start", "ink")

ROW_Y0, ROW_H, ROW_GAP = 92, 124, 14
FX = 900          # fix column start
rows = []
for i in range(3):
    y0 = ROW_Y0 + i * (ROW_H + ROW_GAP)
    rows.append((y0, y0 + ROW_H / 2))
    s.rect(0, y0, W, ROW_H, "panel", r=14)

# Row labels (column 1) and counts
# Short labels (user comment 2026-12-13: 精簡文字)
LABELS = [("兄弟被排成父子", "11 棵"), ("父子 CCF 太接近", "4 棵"), ("少量突變的 subclone", "14 棵")]
for (y0, cy), (lab, n) in zip(rows, LABELS):
    if lab.endswith(" subclone"):  # two lines so it does not run into the tree
        s.text(24, cy - 30, lab[:-9], "h", "start", "ink")
        s.text(24, cy - 4, "subclone", "h", "start", "ink")
        s.text(24, cy + 38, n, "big", "start", "mut")
        continue
    s.text(24, cy - 6, lab, "h", "start", "ink")
    s.text(24, cy + 34, n, "big", "start", "mut")

# ---- row 1: branching -> linear chain (siblings stacked) ----
y0, cy = rows[0]
(c2x, c2y), (c3x, c3y) = branch_tree(250, cy, dy=34)
s.text(c2x + 22, c2y + 7, "0.42", "s", "start", "mut")
s.text(c3x + 22, c3y + 7, "0.33", "s", "start", "mut")
s.arrow(410, cy, 588, cy, None, "ink2", 2.5)
pts = chain(610, cy, ["normal", "c1", "c2", "c3"])
s.text(pts[2][0], cy + 38, "0.42", "s", "middle", "mut")
s.text(pts[3][0], cy + 38, "0.33", "s", "middle", "mut")

# ---- row 2: linear with close CCF -> merged ----
y0, cy = rows[1]
pts = chain(238, cy + 6, ["normal", "c1", "c2", "c3"], gap=40)
(c2x, c2y), (c3x, c3y) = pts[2], pts[3]
s.path(f"M{c2x},{c2y - 17} Q{(c2x + c3x) / 2},{c2y - 42} {c3x},{c3y - 17}", "mut", 2.5, dash=True)
s.text((c2x + c3x) / 2, c2y - 40, "差 0.02", "s", "middle", "mut")
s.text(c2x - 4, c2y + 38, "0.94", "s", "middle", "mut")
s.text(c3x + 6, c3y + 38, "0.92", "s", "middle", "mut")
s.arrow(392, cy + 6, 588, cy + 6, None, "ink2", 2.5)
chain(610, cy + 6, ["normal", "c1", ("c2", "c3")])

# ---- row 3: tiny clone -> missed ----
y0, cy = rows[2]
c2, c3 = branch_tree(250, cy - 4, dy=30, r3=6)
s.text(c3[0] + 14, c3[1] + 6, "CCF < 0.05 或 < 30 SNV", "s", "start", "mut")
s.arrow(372, cy - 4, 588, cy - 4, None, "ink2", 2.5)
chain(610, cy - 4, ["normal", "c1", "c2"], gap=44)

# ---- fix column ----
for i, (y0, cy) in enumerate(rows):
    s.arrow(772, cy, FX - 16, cy, None, "line2" if i == 2 else "hp1", 3, head=10)
# row 1: ② read pairs, siblings never give 11
y0, cy = rows[0]
badge2(FX + 20, cy - 22)
s.text(FX + 46, cy - 14, "讀數配對", "h", "start", "hp1")
s.text(FX + 6, cy + 34, "兄弟 clone 沒有", "b", "start", "ink")  # user comment 2026-12-12
glyph(FX + 172, cy + 27, "11")
s.text(FX + 220, cy + 34, "11", "n", "start", "ink")
# row 2: ② read pairs, a 10 read proves two clones
y0, cy = rows[1]
badge2(FX + 20, cy - 22)
s.text(FX + 46, cy - 14, "讀數配對", "h", "start", "hp1")
glyph(FX + 18, cy + 27, "10")
s.text(FX + 66, cy + 34, "有 10 → 兩群", "b", "start", "ink")
# row 3: not a diplosim feature
y0, cy = rows[2]
s.text(FX + 6, cy - 6, "更深定序", "h", "start", "mute")
s.text(FX + 6, cy + 28, "更多 SNV", "h", "start", "mute")

# ---- bottom ----
YB = ROW_Y0 + 3 * ROW_H + 2 * ROW_GAP
s.text(20, YB + 36, "其他 3 棵", "b", "start", "mute")
s.text(W - 10, YB + 36, "15 棵：② 讀數配對可能幫上忙", "b", "end", "hp1")

NOTES = ("給 HP 之後，50 棵裡還有 32 棵分不好，這頁看是哪些問題。"
         "第一種 11 棵：真值是分支樹，兩個兄弟 subclone 的 CCF 加起來不超過 1，被排成上下，變成一條直線。"
         "第二種 4 棵：直線樹，親代和子代的 CCF 差不到 0.1，兩群被併成一群。"
         "這兩種，下一個特徵讀數配對可以處理：兄弟 clone 之間不會有 11 的 read，上下就會有；"
         "祖先有、後代沒有的 10 read，直接證明是兩群。"
         "第三種 14 棵：有一個少量突變的 subclone，CCF 小於 0.05，或少於 30 個 SNV；"
         "在 40× 下哪個特徵都救不了，SNV 太少，配對更少，要更深定序或更多 SNV。"
         "剩下 3 棵是其他原因。所以讀數配對可能幫上忙的是 15 棵。")

write_page("hp-gaps", page("hp-gaps", "HP 分相：還沒解決的樹", s, notes=NOTES))
