"""12-09 deck page 5 (clone-tree): how the 8 PacBio clones are arranged into the HG008 tree (示意).

User 2026-12-03: 先畫八株都有的突變就是 main clone；幾株共有的是同一個 subclone；都不同就是自己成為末端 subclone。
User 2026-12-03 correction: use the FULL 8-clone tree of the 12-02 deck page 4 (tree-clarify, left), not the
single-cell-verified tree. Clades (lab_report/hg008_tree/2026-11-26_hg008_full_tree_composition/README.md):
main(8) -> {3, A}; A = all but 3 -> {7, B}; B = all but 3,7 -> {C, D}; C = 1,2 -> {1, 2};
D = 4,5,6,8 -> {E, F}; E = 4,6 -> {4, 6}; F = 5,8 -> {5, 8}.
No SNV counts (示意). Clone names stay off the page (T-3).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 532
s = S("clone-tree", W, H)

# left: mutation table -------------------------------------------------------------------------------------------
CX0, CW, GAP = 62, 36, 5          # first cell x, cell width, gap
ROW_H, PITCH, Y0 = 36, 56, 84
SUB = [  # (letter, clones, color, label color)
    ("A", {1, 2, 4, 5, 6, 7, 8}, "c1", "c4"),
    ("B", {1, 2, 4, 5, 6, 8}, "c5", "c5"),
    ("C", {1, 2}, "c6", "c6"),
    ("D", {4, 5, 6, 8}, "c2", "c2"),
    ("E", {4, 6}, "c3", "c3d"),
    ("F", {5, 8}, "stdis", "stdis"),
]
ROWS = ([({1, 2, 3, 4, 5, 6, 7, 8}, "ink2", "ink", "① 8 株都有 → main clone")]
        + [(have, col, lc, f"② 幾株共有 → subclone {L}") for L, have, col, lc in SUB]
        + [({3}, "line2", "ink", "③ 只有 1 株 → 末端")])


def cx(i):
    return CX0 + (i - 1) * (CW + GAP)


s.text(CX0 - 12, 44, "株號", "s", "end", "ink2")
for i in range(1, 9):
    s.text(cx(i) + CW / 2, 44, str(i), "b", "middle", "ink")

for k, (have, col, lc, lab) in enumerate(ROWS):
    y = Y0 + k * PITCH
    s.rect(8, y - ROW_H / 2 - 5, 396, ROW_H + 10, col, None, r=8, op=0.16)
    s.rect(8, y - ROW_H / 2 - 5, 7, ROW_H + 10, col, None, r=3)
    s.star(32, y, 11, "mut")
    for i in range(1, 9):
        s.rect(cx(i), y - ROW_H / 2, CW, ROW_H, col if i in have else "on", "line2", r=4, sw=1.5)
    s.text(416, y + 7, lab, "b", "start", lc)

# right: the full tree these groups give ---------------------------------------------------------------------------
tag(s, W - 80, 24, "示意", "demo")
NR, LR = 22, 16                    # node radius, leaf (clone) radius
NODE = {"main": (890, 62), "A": (960, 118), "B": (1030, 174), "C": (940, 232), "D": (1100, 232),
        "E": (1040, 290), "F": (1150, 290)}
PARENT = {"A": "main", "B": "A", "C": "B", "D": "B", "E": "D", "F": "D"}
COL = {L: col for L, _h, col, _lc in SUB}
LEAVES = {3: ((800, 118), "main"), 7: ((880, 174), "A"), 1: ((905, 290), "C"), 2: ((975, 290), "C"),
          4: ((1010, 345), "E"), 6: ((1070, 345), "E"), 5: ((1120, 345), "F"), 8: ((1180, 345), "F")}


def edge(p, q, r1, r2, col, sw):
    import math
    ang = math.atan2(q[1] - p[1], q[0] - p[0])
    s.line(p[0] + r1 * math.cos(ang), p[1] + r1 * math.sin(ang),
           q[0] - r2 * math.cos(ang), q[1] - r2 * math.sin(ang), col, sw)


for L, par in PARENT.items():
    edge(NODE[par], NODE[L], NR, NR, COL[L], 5)
for no, (xy, par) in LEAVES.items():
    edge(NODE[par], xy, NR, LR, "line2", 3)

mx, my = NODE["main"]
s.circle(mx, my, NR, "on", "ink2", 3)
s.text(mx + NR + 12, my + 7, "main clone", "b", "start", "ink")
for L, col in COL.items():
    x, y = NODE[L]
    s.circle(x, y, NR, "on", None)
    s.circle(x, y, NR, col, col, 3, op=0.3)
    s.circle(x, y, NR, None, col, 3)
    s.text(x, y + 8, L, "b", "middle", "ink")
for no, ((x, y), _) in LEAVES.items():
    s.circle(x, y, LR, "on", "cellline", 2)
    s.text(x, y + 7, str(no), "s", "middle", "ink")

# zoom: subclone E and its two clones, with one example SNV each ---------------------------------------------------
ZX0, ZX1 = 990, 1096                       # highlight box around E, 4, 6
s.rect(ZX0, 262, ZX1 - ZX0, 104, None, "c3d", r=10, dash=True, sw=2)
IX0, IX1, IY0, IY1 = 700, 1196, 384, 528   # zoom panel
s.line(ZX0, 366, IX0 + 200, IY0, "c3d", 1.5, dash=True)
s.line(ZX1, 366, IX1, IY0, "c3d", 1.5, dash=True)
s.rect(IX0, IY0, IX1 - IX0, IY1 - IY0, "on", "c3d", r=12, sw=2)
s.text(IX0 + 14, IY0 + 28, "放大：subclone E", "s", "start", "c3d")
ZE, Z4, Z6 = (780, 466), (900, 450), (900, 504)
edge(ZE, Z4, 24, 18, "line2", 3)
edge(ZE, Z6, 24, 18, "line2", 3)
s.circle(*ZE, 24, "on", None)
s.circle(*ZE, 24, "c3", "c3", 3, op=0.3)
s.circle(*ZE, 24, None, "c3", 3)
s.text(ZE[0], ZE[1] + 8, "E", "b", "middle", "ink")
s.star(ZE[0] - 22, ZE[1] + 44, 10, "mut")
s.text(ZE[0] - 6, ZE[1] + 51, "SNV3", "s", "start", "c3d")
for (x, y), no, own in [(Z4, 4, "SNV1"), (Z6, 6, "SNV2")]:
    s.circle(x, y, 18, "on", "cellline", 2)
    s.text(x, y + 7, str(no), "s", "middle", "ink")
    s.star(x + 36, y, 10, "mut")
    s.text(x + 52, y + 7, own, "s", "start", "ink")
    s.star(x + 116, y, 10, "mut")              # shared SNV3: both 4 and 6 carry it -> infer E
    s.text(x + 132, y + 7, "SNV3", "s", "start", "c3d")

TITLE = "8 株共有的突變排出 HG008 完整演化樹"
NOTES = ("這頁用示意圖說明 8 株怎麼排成完整的演化樹。左邊每一列是一組突變，上色的格子代表這株有這組突變，顏色和右邊樹上的節點相同。"
         "第一列 8 株都有，就是 main clone 的突變，放在樹的最上面。"
         "接著看幾株共有：除了 3 號以外的 7 株共有的是 A，再去掉 7 號的 6 株共有的是 B；"
         "B 底下分成兩支，1、2 號共有的是 C，4、5、6、8 號共有的是 D；D 再分成 4、6 號的 E 和 5、8 號的 F。"
         "越少株共有，位置越下層。最後一列只有 1 株有，就是那一株自己的末端。"
         "右邊的樹照這個規則排出來，顏色和左邊的列對應，就是上週第 4 頁的 8 株完整樹。下面放大 subclone E：4、6 號株旁邊都標了 SNV3，兩株都有這個突變，才反推出它們有共同祖先 E，所以 SNV3 放在 E；SNV1 只有 4 號株有，SNV2 只有 6 號株有，各自是末端。")

write_page("clone-tree", page("clone-tree", TITLE, s, notes=NOTES))
