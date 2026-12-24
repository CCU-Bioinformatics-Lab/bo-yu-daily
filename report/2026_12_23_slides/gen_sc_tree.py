"""12-23 deck page 3 (sc-tree): an evolution tree can be shown completely by single cells.

Left: the shared 3-clone tree (shape of report/tree_recon_basics/gen_isa.py, no HP bars), SNV stars on the edges:
main edge 1 (green; was 2, unified with other pages), edge to subclone 1 one (purple), edge to subclone 2 one (yellow). Star colour = clone where the
SNV arose (gen_isa.py SNVCOL). Middle: a double-headed arrow. Right: 4 cells per clone, tinted by clone colour,
each with its stars inside; ISA: subclone cells keep main's SNV. Pure picture (BRIEF.md, user 2026-12-12).
"""
from slidekit import S, page, write_page, COLORS

W, H = 1200, 600
s = S("sc-tree", W, H)
R = 42
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}  # same as gen_isa.py

Y = {"main": 320, "sub1": 160, "sub2": 480}
NRM, MAIN, SUB1, SUB2 = (80, Y["main"]), (290, Y["main"]), (500, Y["sub1"]), (500, Y["sub2"])

# column labels ----------------------------------------------------------------------------------------------------
s.text(290, 44, "演化樹", "big", "middle", "ink")
s.text(905, 44, "單細胞", "big", "middle", "ink")

# left: tree --------------------------------------------------------------------------------------------------------
s.line(NRM[0] + R, NRM[1], MAIN[0] - R, MAIN[1], "line2", 5)
for c in (SUB1, SUB2):
    sgn = -1 if c[1] < MAIN[1] else 1
    s.line(MAIN[0] + R * .7, MAIN[1] + sgn * R * .7, c[0] - R * .7, c[1] - sgn * R * .7, "line2", 5)
s.circle(*NRM, R, "normal", "cellline", 1.5)
for (x, y), col in [(MAIN, "c1"), (SUB1, "c2"), (SUB2, "c3")]:
    s.circle(x, y, R, "on", col, 4)
# SNV stars on the edges
s.star(186, Y["main"], 15, SNVCOL[1])  # 1 main SNV, same as pages 1, 2, 5, 6 (E-1)
s.star((MAIN[0] + SUB1[0]) / 2, (MAIN[1] + SUB1[1]) / 2, 15, SNVCOL[2])
s.star((MAIN[0] + SUB2[0]) / 2, (MAIN[1] + SUB2[1]) / 2, 15, SNVCOL[3])
# clone names
s.text(NRM[0], NRM[1] + R + 30, "正常", "t", "middle", "ink2")  # user comment 2026-12-12
s.text(MAIN[0], MAIN[1] + R + 30, "main", "t", "middle", "c1")
s.text(SUB1[0], SUB1[1] - R - 14, "subclone 1", "t", "middle", "c2")
s.text(SUB2[0], SUB2[1] + R + 30, "subclone 2", "t", "middle", "c3")

# middle: double-headed arrow ---------------------------------------------------------------------------------------
AY, AX0, AX1 = Y["main"], 588, 708
s.arrow(AX1, AY, AX0, AY, c="ink2", sw=8, head=26)  # user comment 2026-12-12: one arrow pointing left (cells -> tree)

# right: single cells (10 total: 4 + 3 + 3), aligned with the tree nodes -----------------------------------------------------
CR = 45
CX = [770, 875, 980, 1085]
JIT = [0, -8, 6, -4]
# user comment 2026-12-12: 10 cells in total -> main 4, subclone 1 3, subclone 2 3
GROUPS = [("main", "c1", (1,), 4), ("sub1", "c2", (1, 2), 3), ("sub2", "c3", (1, 3), 3)]
for key, col, snvs, ncell in GROUPS:
    hexcol = COLORS[col]
    xs = CX if ncell == 4 else [x + 52.5 for x in CX[:3]]  # 3 cells centred under the 4-cell row
    for i, x in enumerate(xs):
        y = Y[key] + JIT[i]
        s.raw(f'<circle cx="{x}" cy="{y}" r="{CR}" fill="{hexcol}" fill-opacity="0.16" '
              f'stroke="{hexcol}" stroke-width="3.5"/>')
        n = len(snvs)
        for j, k in enumerate(snvs):
            s.star(x + (j - (n - 1) / 2) * 24, y, 12, SNVCOL[k])

TITLE = "演化樹與單細胞：同一件事的兩種畫法"
NOTES = ("左邊是我們每頁都會用的三個 clone 的演化樹：灰色正常細胞先變成綠色的 main clone，"
         "路上發生一個綠色的 SNV；之後分出兩支，往上的 subclone 1 多一個紫色 SNV，往下的 subclone 2 多一個黃色 SNV。"
         "星星的顏色就是這個 SNV 在哪個 clone 發生。中間的箭頭指向左邊，是說從單細胞就能把這棵樹完整排出來。"
         "右邊一共十顆細胞，每一排是一個 clone：main 四顆、兩個 subclone 各三顆。main 的細胞裡有一顆綠星；subclone 1 的細胞有一顆綠星加一顆紫星；"
         "subclone 2 的細胞有一顆綠星加一顆黃星。這就是 ISA，無限位點假設：每個位置只突變一次，"
         "後代會一直帶著祖先的 SNV，所以兩個 subclone 都保留 main 的一顆綠星。")

write_page("sc-tree", page("sc-tree", TITLE, s, notes=NOTES))
