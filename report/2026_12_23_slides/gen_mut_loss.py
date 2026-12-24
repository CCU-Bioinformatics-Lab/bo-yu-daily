"""Page 9 (mut-loss): a main-clone SNV disappears in subclone 1 because the copy carrying it is lost.
Pure picture (BRIEF P9, user 2026-12-12). CONIPHER left | black divider | diplosim right.

Same 3-clone tree as page 6 (gen_conipher_vs_diplosim.py): normal -> main -> subclone 1 (top) / subclone 2 (bottom).
Star colour = clone where the SNV arose (green main, purple subclone 1, yellow subclone 2).
Red lightning bolt "loss" on the main -> subclone 1 branch (page 5 icon).
Left: stars only; subclone 1 shows the missing green star as a faint dashed outline star.
Right: HP1/HP2 bars; green star on HP1 in main; subclone 1 HP1 gone (empty red dashed box, page 4/5 icon) and the
green star with it (faint dashed outline); purple star on HP2; subclone 2 keeps HP1 with green + yellow stars.
Facts: both simulators can do this (CONIPHER --prop-mutloss-positions; diplosim loss_A / cnloh_A), BRIEF P9.
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 566
s = S("mut-loss", W, H)
R = 58
BW, BH = 100, 15
HPGAP = 34
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
SNVPOS = {1: ("hp1", -18), 2: ("hp2", 22), 3: ("hp1", 22)}  # (bar, x offset), as page 6
TOPY = 6  # shift tree down to make room for labels


def tree(x0, hp):
    nrm, c1, c2, c3 = (x0 + 72, 300 + TOPY), (x0 + 250, 300 + TOPY), (x0 + 460, 165 + TOPY), (x0 + 460, 435 + TOPY)
    icons.edge(s, nrm, c1, R, sw=5)
    e1, _ = icons.fork(s, c1, c2, c3, R, out=(.7, .7), into=(.8, .55))
    # nodes: (centre, colour, stars present, stars lost)
    for p, col, snvs, lost in ((nrm, "normal", (), ()), (c1, "c1", (1,), ()), (c2, "c2", (2,), (1,)), (c3, "c3", (1, 3), ())):
        if hp:      # the lost star goes with its bar: HP1 of subclone 1
            stars = {h: [(SNVPOS[k][1], 17, SNVCOL[k], "gone" if k in lost else "on_bar") for k in snvs + lost if SNVPOS[k][0] == h]
                     for h in ("hp1", "hp2")}
            bars = [("gone" if lost else "hp1", stars["hp1"]), ("hp2", stars["hp2"])]
            icons.hp_cell(s, *p, R, bars, BW, BH, HPGAP, col, 2 if col == "normal" else 4, sw_gone=2.5)
        else:
            icons.snv_cell(s, *p, R, col, [(SNVCOL[k], "gone") if k in lost else SNVCOL[k] for k in sorted(snvs + lost)], 40, 17)
    # loss bolt on main -> subclone 1
    bx, by = (e1[0] + e1[2]) / 2, (e1[1] + e1[3]) / 2
    icons.bolt(s, bx, by, 1.3)
    s.text(bx - 34, by - 8, "loss", "big", "end", "mut")
    # minimal node labels
    s.text(c1[0], c1[1] + R + 34, "main", "b", "middle", "c1")
    s.text(c2[0], c2[1] - R - 14, "subclone 1", "b", "middle", "c2")
    s.text(c3[0], c3[1] + R + 30, "subclone 2", "b", "middle", "c3d")


# left: CONIPHER (baseline)
s.rect(0, 0, 585, H, "panel", r=14)
s.text(292, 46, "CONIPHER", "big", "middle", "ink")
tree(20, hp=False)

# right: diplosim
s.rect(615, 0, 585, H, "panel", r=14)
s.text(907, 46, "diplosim", "big", "middle", "ink")
tree(635, hp=True)

# black divider (page 7 layout)
s.line(600, 8, 600, H - 8, "ink", 4)

# HP legend (once)
s.bar(1060, 304, 40, "hp1", BH)
s.text(1110, 318, "HP1", "b", "start", "hp1")
s.bar(1060, 344, 40, "hp2", BH)
s.text(1110, 358, "HP2", "b", "start", "hp2")

TITLE = "突變跟著拷貝一起消失"
NOTES = ("左邊 CONIPHER、右邊 diplosim，是同一棵樹。main clone 有一顆綠色 SNV，"
         "但 main 到 subclone 1 的分支上發生 loss，帶著綠星的那條拷貝被丟掉，所以 subclone 1 只剩自己的紫星，"
         "subclone 2 綠星黃星都在。看起來 subclone 1 沒有 main 的突變，好像違反 ISA。"
         "兩個模擬器都做得出來，差別是 CONIPHER 只看得到綠星不見了；"
         "diplosim 看得到綠星原本在 HP1，subclone 1 的 HP1 整條變成紅虛線框，綠星跟著消失。")

write_page("mut-loss", page("mut-loss", TITLE, s, notes=NOTES))
