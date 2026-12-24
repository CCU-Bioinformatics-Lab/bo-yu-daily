"""Page 6 (conipher-vs-diplosim): the same 3-clone tree as CONIPHER sees it (left, baseline) and as diplosim
simulates it (right). Pure picture (BRIEF P6, user 2026-12-12).

Left: each node holds only its SNV stars (ISA: subclones keep main's star). Right: each node holds an HP1 bar
and an HP2 bar; each star sits on HP1 or HP2, and a descendant keeps the star on the same HP.
Tree shape and HP star placement follow report/tree_recon_basics/gen_isa.py tree().
Star colour = clone where the SNV arose (SNVCOL, BRIEF exception).
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 580
s = S("conipher-vs-diplosim", W, H + 60)
R = 58
BW, BH = 100, 15
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
SNVPOS = {1: ("hp1", -18), 2: ("hp2", 22), 3: ("hp1", 22)}  # (bar, x offset)
HPGAP = 34


def tree(x0, hp):
    nrm, c1, c2, c3 = (x0 + 72, 300), (x0 + 250, 300), (x0 + 460, 165), (x0 + 460, 435)
    icons.edge(s, nrm, c1, R, sw=5)
    icons.fork(s, c1, c2, c3, R, out=(.7, .7), into=(.8, .55))
    s.text(nrm[0], nrm[1] + R + 34, "正常", "t", "middle", "ink2")  # user comment 2026-12-12
    for p, col, snvs in ((nrm, "normal", ()), (c1, "c1", (1,)), (c2, "c2", (1, 2)), (c3, "c3", (1, 3))):
        if hp:
            bars = [(h, [(SNVPOS[k][1], 17, SNVCOL[k], "on_bar") for k in snvs if SNVPOS[k][0] == h]) for h in ("hp1", "hp2")]
            icons.hp_cell(s, *p, R, bars, BW, BH, HPGAP, col, 2 if col == "normal" else 4)
        else:
            icons.snv_cell(s, *p, R, col, [SNVCOL[k] for k in snvs], 40, 17)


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
