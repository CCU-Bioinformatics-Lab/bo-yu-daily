"""Page 6 (conipher-vs-diplosim): the same 3-clone tree as CONIPHER sees it (left, baseline) and as diplosim
simulates it (right). Pure picture (BRIEF P6, user 2026-12-12).

Left: each node holds only its SNV stars (ISA: subclones keep main's star). Right: each node holds an HP1 bar
and an HP2 bar; each star sits on HP1 or HP2, and a descendant keeps the star on the same HP.
Tree shape and HP star placement follow report/tree_recon_basics/gen_isa.py tree().
Star colour = clone where the SNV arose (SNVCOL, BRIEF exception).
"""
from slidekit import S, page, write_page

W, H = 1200, 580
s = S("conipher-vs-diplosim", W, H + 60)
R = 58
BW, BH = 100, 15
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
SNVPOS = {1: (-1, -18), 2: (1, 22), 3: (-1, 22)}  # (HP: -1 = HP1 top, 1 = HP2 bottom, x offset)
HPDY = 17


def ostar(x, y, r, fill):
    """Star with a white outline so it stays visible on a coloured HP bar (same star as S.star)."""
    import math
    pts = [(x + (r if i % 2 == 0 else r * .45) * math.cos(-math.pi / 2 + i * math.pi / 5),
            y + 2 + (r if i % 2 == 0 else r * .45) * math.sin(-math.pi / 2 + i * math.pi / 5)) for i in range(10)]
    s.poly(pts, fill, "on", 2.5)


def tree(x0, hp):
    nrm, c1, c2, c3 = (x0 + 72, 300), (x0 + 250, 300), (x0 + 460, 165), (x0 + 460, 435)
    s.line(nrm[0] + R, nrm[1], c1[0] - R, c1[1], "line2", 5)
    s.line(c1[0] + R * .7, c1[1] - R * .7, c2[0] - R * .8, c2[1] + R * .55, "line2", 5)
    s.line(c1[0] + R * .7, c1[1] + R * .7, c3[0] - R * .8, c3[1] - R * .55, "line2", 5)
    s.text(nrm[0], nrm[1] + R + 34, "正常", "t", "middle", "ink2")  # user comment 2026-12-12
    for (x, y), col, snvs in [(nrm, "cellline", ()), (c1, "c1", (1,)), (c2, "c2", (1, 2)), (c3, "c3", (1, 3))]:
        if col == "cellline":
            s.circle(x, y, R, "normal", "cellline", 2)
        else:
            s.circle(x, y, R, "on", col, 4)
        if hp:
            s.bar(x - BW / 2, y - HPDY, BW, "hp1", BH)
            s.bar(x - BW / 2, y + HPDY, BW, "hp2", BH)
            for k in snvs:
                side, dx = SNVPOS[k]
                ostar(x + dx, y + side * HPDY, 17, SNVCOL[k])
        else:
            for j, k in enumerate(snvs):
                s.star(x + (j - (len(snvs) - 1) / 2) * 40, y, 17, SNVCOL[k])


# left: CONIPHER (baseline)
s.rect(0, 0, 585, H, "panel", r=14)
s.text(292, 52, "CONIPHER", "big", "middle", "ink")
tree(20, hp=False)

# right: diplosim
s.rect(615, 0, 585, H, "panel", r=14)
s.text(907, 52, "diplosim", "big", "middle", "ink")
tree(635, hp=True)
# HP legend
s.bar(1060, 274, 40, "hp1", BH)
s.text(1110, 288, "HP1", "b", "start", "hp1")
s.bar(1060, 314, 40, "hp2", BH)
s.text(1110, 328, "HP2", "b", "start", "hp2")

# user comment 2026-12-12: both trees follow the infinite sites assumption
from slidekit import tag
tw = 150
tag(s, W / 2 - tw / 2, H + 40, "ISA 假設", "demo")

TITLE = "CONIPHER 與 diplosim 的演化樹"
NOTES = ("這頁把同一棵三個 clone 的樹畫成兩個版本，兩邊都照 ISA 假設：每個位置只突變一次，後代會帶著祖先的 SNV。灰色的是正常細胞。左邊是 CONIPHER：每個節點裡只有星星，"
         "星星的顏色代表這個 SNV 在哪個 clone 發生，main clone 有一顆綠星，上面的 subclone 帶著綠星再加一顆紫星，"
         "下面的 subclone 帶著綠星再加一顆黃星。右邊是 diplosim：同一棵樹，每個節點裡多了兩條染色體，藍色是 HP1、橘色是 HP2，"
         "每顆星都落在其中一條上。綠星在 HP1，兩個 subclone 裡的綠星也都還在 HP1；紫星在 HP2，黃星在 HP1。"
         "所以兩邊的差別就是：CONIPHER 只知道 SNV 屬於哪個 clone，diplosim 還多記了 SNV 在哪一條 HP 上。")

write_page("conipher-vs-diplosim", page("conipher-vs-diplosim", TITLE, s, notes=NOTES))
