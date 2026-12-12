"""P2 two-data: the simulator's two kinds of data, side by side (BRIEF.md P2; pure picture, no sentences).

Left: the shared 3-clone tree (tree_recon_basics/gen_isa.py shape, HP version: normal -> main -> subclone 1 / 2,
star colour = clone where the SNV arose). Right: bulk reads at one SNV, IGV style (BIO_DRAWING_RULES B):
HP1 bar with the SNV (red star), reads under it (solid red dot = alt, hollow red circle = ref); HP2 reads all ref.
A thin arrow from tree to reads: the reads are the same tumour's data.
"""
from slidekit import S, page, write_page

W, H = 1200, 600
s = S("two-data", W, H + 64)
# user comment 2026-12-12: label the whole figure "模擬器輸出"; drawing shifted down 64
s.text(W / 2, 38, "模擬器輸出", "big", "middle", "ink")
s.raw('<g transform="translate(0,64)">')
R, BW, BH = 50, 86, 13
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}            # same as gen_isa.py
SNVPOS = {1: (-1, -14), 2: (1, 18), 3: (-1, 18)}  # (-1 = HP1 top, 1 = HP2 bottom, x offset)

# ---- left: evolution tree ---------------------------------------------------------------------------------
LW = 520
s.rect(0, 0, LW, H, "panel", r=12)
s.text(LW / 2, 50, "演化樹", "h", "middle", "ink")
nrm, c1, c2, c3 = (85, 320), (255, 320), (430, 200), (430, 440)
s.line(nrm[0] + R, nrm[1], c1[0] - R, c1[1], "line2", 5)
s.line(c1[0] + R * .8, c1[1] - R * .6, c2[0] - R * .8, c2[1] + R * .6, "line2", 5)
s.line(c1[0] + R * .8, c1[1] + R * .6, c3[0] - R * .8, c3[1] - R * .6, "line2", 5)
for (x, y), col, snvs in [(nrm, None, ()), (c1, "c1", (1,)), (c2, "c2", (1, 2)), (c3, "c3", (1, 3))]:
    if col is None:
        s.circle(x, y, R, "normal", "cellline", 2)
    else:
        s.circle(x, y, R, "on", col, 4)
    # user comment 2026-12-12: no HP1/HP2 bars in this tree, stars only
    for j, k in enumerate(snvs):
        s.star(x + (j - (len(snvs) - 1) / 2) * 30, y, 14, SNVCOL[k])

# ---- connector: same tumour -> its bulk data ---------------------------------------------------------------
s.arrow(LW + 8, 320, 592, 320, None, "line2", 3, head=12)

# ---- right: bulk reads at one SNV ------------------------------------------------------------------------
RX = 600
s.rect(RX, 0, W - RX, H, "panel", r=12)
s.text((RX + W) / 2, 50, "bulk 定序資料", "h", "middle", "ink")
X0, X1, SX = 700, 1160, 930          # reference bar span, SNV position
s.line(SX, 92, SX, 520, "line2", 1.5, dash=True)


def reads(y0, spans, alts):
    for j, (a, b) in enumerate(spans):
        y = y0 + j * 26
        s.line(a, y, b, y, "ink", 3)
        if j in alts:
            s.circle(SX, y, 8, "mut")
        else:
            s.circle(SX, y, 7, "on", "mut", 2.5)


HP1Y, HP2Y = 110, 330
s.bar(X0, HP1Y, X1 - X0, "hp1", 18)
s.text(X0 - 14, HP1Y + 8, "HP1", "b", "end", "hp1")
s.star(SX, HP1Y, 15)
reads(HP1Y + 40, [(720, 1010), (800, 1120), (740, 960), (860, 1150), (710, 1040), (820, 1090)], {0, 1, 3, 4})
s.bar(X0, HP2Y, X1 - X0, "hp2", 18)
s.text(X0 - 14, HP2Y + 8, "HP2", "b", "end", "hp2")
reads(HP2Y + 40, [(760, 1060), (710, 990), (840, 1140), (780, 1100), (880, 1150)], set())

# legend
LY = 560
s.circle(760, LY - 7, 8, "mut")
s.text(778, LY, "alt", "b", "start", "ink")
s.circle(880, LY - 7, 7, "on", "mut", 2.5)
s.text(898, LY, "ref", "b", "start", "ink")

s.raw("</g>")

TITLE = "模擬器的兩種資料：演化樹與 bulk 定序資料"
NOTES = ("上面寫的是模擬器輸出：模擬器產生兩種資料，左邊和右邊各一種。左邊是演化樹：灰色的正常細胞變成綠色的主 clone，"
         "主 clone 再分出上面紫色和下面黃色兩個 subclone。"
         "星星是 SNV，顏色代表它在哪個 clone 發生，subclone 都帶著主 clone 的綠色 SNV。"
         "右邊是同一個腫瘤的 bulk 定序資料，只看一個 SNV 的位置。上面藍色是 HP1，紅星就是這個 SNV，落在 HP1 上；"
         "下面一條條黑線是蓋過這個位置的 read。HP1 的 read 有的在位置上是實心紅點，代表帶這個 SNV，是 alt；"
         "有的是空心紅圈，沒有帶，是 ref。下面橘色 HP2 的 read 全部都是空心，全是 ref。")

write_page("two-data", page("two-data", TITLE, s, notes=NOTES))
