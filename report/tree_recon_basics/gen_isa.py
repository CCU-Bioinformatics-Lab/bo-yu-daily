"""Page 10 (isa): the HP clone tree is built on the infinite sites assumption (ISA).

Top: the usual ISA picture without HP (each site mutates once; descendants carry ancestral SNVs).
Bottom: the same tree with HP1/HP2 bars: an SNV stays on the HP where it arose in every descendant subclone.
2026-11-21 comment (user): drop the "events that break ISA" row; top = ISA without HP, bottom = HP version,
with one line saying the HP tree is built on ISA. The three papers (Kuipers 2017, Takahashi 2022,
Demeulemeester 2022) and their numbers stay in BRIEF.md, not on the page.
Layout borrowed from Kuipers 2017 Fig. 1 (cell holding two chromosome bars) and SCITE Fig. 1 (descendants keep
the ancestral stars).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 580
s = S("isa", W, H)
BW, BH = 76, 12
R = 42
RX = 760  # right text column


SNVCOL = {1: "c1", 2: "c2", 3: "c3"}  # star colour = clone where the SNV arose (same exception as page 4)
SNVPOS = {1: (-1, -12), 2: (1, 16), 3: (-1, 16)}  # (HP: -1 = HP1 top, 1 = HP2 bottom, x offset)


def tree(y0, hp):
    """Normal -> clone 1 -> {clone 2, clone 3}. SNV1 on the first edge, SNV2 on 1->2, SNV3 on 1->3."""
    nrm, c1, c2, c3 = (100, y0 + 150), (330, y0 + 150), (590, y0 + 88), (590, y0 + 212)
    s.line(nrm[0] + R, nrm[1], c1[0] - R, c1[1], "line2", 4)
    s.line(c1[0] + R * .8, c1[1] - R * .6, c2[0] - R, c2[1], "line2", 4)
    s.line(c1[0] + R * .8, c1[1] + R * .6, c3[0] - R, c3[1], "line2", 4)
    for (x, y), col, snvs in [(nrm, "cellline", ()), (c1, "c1", (1,)), (c2, "c2", (1, 2)), (c3, "c3", (1, 3))]:
        if col == "cellline":
            s.circle(x, y, R, "normal", "cellline", 1.5)
        else:
            s.circle(x, y, R, "on", col, 3)
        if hp:
            s.bar(x - BW / 2, y - 11, BW, "hp1", BH)
            s.bar(x - BW / 2, y + 11, BW, "hp2", BH)
            for k in snvs:
                side, dx = SNVPOS[k]
                s.star(x + dx, y + side * 11, 10, SNVCOL[k])
        else:
            for j, k in enumerate(snvs):
                sx = x + (j - (len(snvs) - 1) / 2) * 30
                s.star(sx, y - 6, 12, SNVCOL[k])
                s.text(sx, y + 24, f"{k}", "s", "middle", SNVCOL[k])
    s.text(nrm[0], nrm[1] + R + 26, "正常細胞", "t", "middle", "ink2")
    s.text(c1[0], c1[1] + R + 26, "clone 1", "t", "middle", "c1")
    s.text(c2[0] + R + 12, c2[1] + 7, "clone 2", "t", "start", "c2")
    s.text(c3[0] + R + 12, c3[1] + 7, "clone 3", "t", "start", "c3")
    s.star(215, y0 + 150, 11, SNVCOL[1])
    s.text(140, y0 + 126, "SNV1 在 HP1 發生" if hp else "SNV1 發生", "s", "start", "ink")
    s.star(465, y0 + 115, 11, SNVCOL[2])
    s.text(370, y0 + 88, "SNV2 在 HP2 發生" if hp else "SNV2 發生", "s", "start", "ink")
    s.star(465, y0 + 185, 11, SNVCOL[3])
    s.text(400, y0 + 246, "SNV3 在 HP1 發生" if hp else "SNV3 發生", "s", "start", "ink")


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, n, "b", "middle", "on")


# ① ISA without HP ------------------------------------------------------------------------------------
s.rect(0, 0, W, 270, "panel", r=12)
badge(26, 30, "1")
s.text(50, 38, "ISA（無限位點假設）：沒有 HP 的演化樹", "h", "start", "ink")
tag(s, 1110, 34, "示意", "demo")
tree(0, hp=False)
for k in (1, 2, 3):
    s.star(RX + 8 + (k - 1) * 100, 92, 10, SNVCOL[k])
    s.text(RX + 22 + (k - 1) * 100, 99, f"SNV{k}", "s", "start", SNVCOL[k])
for j, (txt, sub) in enumerate([("每個位置只突變一次", ""), ("後代都帶著祖先的 SNV", "clone 2、3 都有 SNV1，各自再多一個")]):
    y = 146 + j * 58
    s.text(RX, y, "✓", "h", "start", "stok")
    s.text(RX + 30, y, txt, "t", "start", "ink")
    if sub:
        s.text(RX + 30, y + 26, sub, "s", "start", "ink2")

# arrow between the two panels
s.arrow(330, 272, 330, 300, None, "ink2", 3)
s.text(350, 294, "加上 HP（每個 SNV 落在 HP1 或 HP2）", "s", "start", "ink2")

# ② ISA with HP -----------------------------------------------------------------------------------------
Y2 = 306
s.rect(0, Y2, W, H - Y2, "panel", r=12)
badge(26, Y2 + 30, "2")
s.text(50, Y2 + 38, "HP 版演化樹：同樣建立在 ISA 上", "h", "start", "ink")
tree(Y2 - 12, hp=True)
s.bar(RX, Y2 + 72, 40, "hp1", BH)
s.text(RX + 48, Y2 + 79, "HP1", "s", "start", "hp1")
s.bar(RX + 104, Y2 + 72, 40, "hp2", BH)
s.text(RX + 152, Y2 + 79, "HP2", "s", "start", "hp2")
s.text(RX, Y2 + 104, "HP1、HP2＝兩條親源染色體（haplotype）", "s", "start", "ink2")
# 2026-11-22 comment: the per-SNV ✓ lines repeated the edge labels ("SNV1 在 HP1 發生"), so they were removed.
s.rect(RX - 12, Y2 + 140, W - RX - 8, 56, "hl", r=8)
s.text(RX, Y2 + 164, "SNV 落在哪條 HP，", "b", "start", "ink")
s.text(RX, Y2 + 190, "後代 subclone 的同一個 SNV 也在那條 HP", "t", "start", "ink")

TITLE = "HP 版演化樹建立在 ISA 上：後代 subclone 的 SNV 留在同一條 HP"
NOTES = ("這頁要看的是：我們加了 HP 的演化樹，是建立在 ISA，也就是無限位點假設上。"
         "上面是一般沒有 HP 的 ISA 示意，星星的顏色代表它在哪個 clone 發生：正常細胞變成 clone 1 時發生綠色的 SNV1，之後分出 clone 2 和 clone 3，兩個都帶著 SNV1；clone 2 自己又多了紫色的 SNV2，clone 3 多了黃色的 SNV3。"
         "ISA 的意思就是右邊兩個勾：每個位置只突變一次，後代都帶著祖先的 SNV。"
         "下面是同一棵樹加上 HP：每個細胞畫兩條染色體，藍色是 HP1、橘色是 HP2。SNV1 在 HP1 發生，clone 2、clone 3 的 SNV1 也都在 HP1；SNV2 在 HP2 發生，clone 2 的 SNV2 也在 HP2；SNV3 在 HP1 發生，clone 3 的 SNV3 也在 HP1。"
         "黃色框是這頁的重點：SNV 落在哪條 HP，後代 subclone 裡同一個 SNV 也在那條 HP。")

write_page("isa", page("isa", TITLE, s, notes=NOTES))
