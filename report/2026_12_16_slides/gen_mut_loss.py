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
import math

from slidekit import S, page, write_page

W, H = 1200, 566
s = S("mut-loss", W, H)
R = 58
BW, BH = 100, 15
HPDY = 17
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
SNVPOS = {1: (-1, -18), 2: (1, 22), 3: (-1, 22)}  # (HP: -1 = HP1 top, 1 = HP2 bottom, x offset), as page 6
COLHEX = {"c1": "#2EA57F", "c2": "#8456C4", "c3": "#D8A31E"}
TOPY = 6  # shift tree down to make room for labels


def starpts(x, y, r):
    return [(x + (r if i % 2 == 0 else r * .45) * math.cos(-math.pi / 2 + i * math.pi / 5),
             y + 2 + (r if i % 2 == 0 else r * .45) * math.sin(-math.pi / 2 + i * math.pi / 5)) for i in range(10)]


def ostar(x, y, r, fill):
    """Star with a white outline so it stays visible on a coloured HP bar (as page 6)."""
    s.poly(starpts(x, y, r), fill, "on", 2.5)


def gone_star(x, y, r, col):
    """Lost SNV: faint dashed outline star where it was."""
    d = " ".join(f"{a:.1f},{b:.1f}" for a, b in starpts(x, y, r))
    s.raw(f'<polygon points="{d}" fill="none" stroke="{COLHEX[col]}" stroke-width="2.2" '
          f'stroke-dasharray="4 3" opacity="0.75"/>')


def bolt(x, y, sc=1.0):
    """Red lightning bolt (page 5): the event happens on this branch."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], "mut", "on", 1.5)


def tree(x0, hp):
    nrm, c1, c2, c3 = (x0 + 72, 300 + TOPY), (x0 + 250, 300 + TOPY), (x0 + 460, 165 + TOPY), (x0 + 460, 435 + TOPY)
    s.line(nrm[0] + R, nrm[1], c1[0] - R, c1[1], "line2", 5)
    e1 = (c1[0] + R * .7, c1[1] - R * .7, c2[0] - R * .8, c2[1] + R * .55)
    s.line(*e1, "line2", 5)
    s.line(c1[0] + R * .7, c1[1] + R * .7, c3[0] - R * .8, c3[1] - R * .55, "line2", 5)
    # nodes: (centre, colour, stars present, stars lost)
    for (x, y), col, snvs, lost in [(nrm, "cellline", (), ()), (c1, "c1", (1,), ()),
                                    (c2, "c2", (2,), (1,)), (c3, "c3", (1, 3), ())]:
        if col == "cellline":
            s.circle(x, y, R, "normal", "cellline", 2)
        else:
            s.circle(x, y, R, "on", col, 4)
        if hp:
            if lost:  # HP1 gone: empty red dashed box where it was
                s.rect(x - BW / 2, y - HPDY - BH / 2 - 3, BW, BH + 6, None, "mut", r=2, dash=True, sw=2.5)
            else:
                s.bar(x - BW / 2, y - HPDY, BW, "hp1", BH)
            s.bar(x - BW / 2, y + HPDY, BW, "hp2", BH)
            for k in snvs:
                side, dx = SNVPOS[k]
                ostar(x + dx, y + side * HPDY, 17, SNVCOL[k])
            for k in lost:
                side, dx = SNVPOS[k]
                gone_star(x + dx, y + side * HPDY, 17, SNVCOL[k])
        else:
            allk = sorted(snvs + lost)
            for j, k in enumerate(allk):
                sx = x + (j - (len(allk) - 1) / 2) * 40
                if k in lost:
                    gone_star(sx, y, 17, SNVCOL[k])
                else:
                    s.star(sx, y, 17, SNVCOL[k])
    # loss bolt on main -> subclone 1
    bx, by = (e1[0] + e1[2]) / 2, (e1[1] + e1[3]) / 2
    bolt(bx, by, 1.3)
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
