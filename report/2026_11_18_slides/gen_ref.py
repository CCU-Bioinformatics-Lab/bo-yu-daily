"""HG008 reference tree, two pages (user 2026-11-14: split "how 8 clones build the tree" from "how single cells check it").

ref-tree  (p3): 8 clone lines -> six plain steps -> the tree; resampling check.
ref-check (p4): 119 single cells -> four plain steps -> 5 clones, single cells in 4; can / cannot prove.

Sources (BRIEF R1): lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/HOW_TREE_WAS_BUILT.md steps 1-9 (7,784 / 1,203 / 3,593;
301 clean shared SNVs, 261 on the tree; branch SNV counts 127 / 4 / 31 / 14 / 17 / 68; bootstrap 1,000; 5 thresholds);
lab_report/hg008_tree/2026-11-07_hg008_sc_check/ (119 cells; 111 / 48 / 16 carriers, 0 violations; example cell: truncal 89 %
(6,936 / 7,784), 127-branch 91 % (115 / 127); another cell 14-branch 0 %; clones 8 / 63 / 32 / 16).
The tree copies report/2026_11_11_slides/gen_res2.py p_tree (user 11-14: draw it as last week); +792 = H private.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # python3 -I does not add the script folder
from slidekit import S, page, write_page, tag  # noqa: E402
from gen_bg import tube, mark, dice  # noqa: E402

RED, PUR, GOLD = "c1", "c2", "c3"     # the three branches single cells support: 127, 14, 68 SNVs
LEAVES = "HGABEFCD"
H = 660


CARD_H = 256


def card(s, x, w, n, title, sub):
    """One step: number badge, icon area y 40-190 (drawn by the caller), plain title, one short line."""
    s.rect(x, 0, w, CARD_H, "panel", None, r=12)
    s.circle(x + 22, 24, 15, "ink2")
    s.text(x + 22, 31, str(n), "b", "middle", "on")
    s.text(x + w / 2, 214, title, "b", "middle")
    s.text(x + w / 2, 242, sub, "s", "middle", "ink2")


def step_arrows(s, xs, w, y=120):
    """w: one width for all cards, or a list of widths."""
    ws = w if isinstance(w, list) else [w] * len(xs)
    for x, cw in zip(xs[:-1], ws):
        s.poly([(x + cw + 3, y - 9), (x + cw + 13, y), (x + cw + 3, y + 9)], "ink2")


def funnel(s, cx, top):
    s.path(f"M{cx - 54} {top} L{cx + 54} {top} L{cx + 12} {top + 70} L{cx + 12} {top + 112} "
           f"L{cx - 12} {top + 112} L{cx - 12} {top + 70} Z", "ink2", 2.5, "on")
    for dx, dy in ((-30, 16), (0, 26), (26, 14), (-12, 44)):
        s.star(cx + dx, top + dy, 8, "mut")
    for dx, dy in ((70, 30), (70, 66)):           # weak calls pushed aside
        s.star(cx + dx, top + dy, 8, "panel3")
        s.xmark(cx + dx, top + dy, 9, "mut", 2.5)
    s.star(cx, top + 134, 8, "mut")


HEX = [(0, 0), (-20, 0), (20, 0), (-10, -17), (10, -17), (-10, 17), (10, 17)]


def clone_tree(s, by, mode):
    """The 11-11 deck's clone tree (report/2026_11_11_slides/gen_res2.py p_tree), same layout, a bit smaller:
    ancestor at the top; H down-left (dashed: defined only by lacking the +127); G A B down-right; then E F and
    C D straight below. Labels left of each circle, new SNVs beside each arrow.
    mode "clones": circles hold the clone lines (tubes). mode "cells": circles hold cells with their stars + counts."""
    r = 34
    root, gH, g2, g3, g4 = (360, by + 44), (180, by + 142), (560, by + 142), (560, by + 240), (560, by + 336)

    def cell(x, y, k):
        s.circle(x, y, 10, "on", "cellline", 1.4)
        if k == "H":
            s.star(x, y + 1, 4.2, "line2")
            return
        cols = [RED, PUR, GOLD][:k]
        for j, c in enumerate(cols):
            s.star(x + (j - (len(cols) - 1) / 2) * 6.5, y + 1, 3.3, c)

    def clone(xy, n, k, tint, letters, dashed=False):
        x, y = xy
        if tint:
            s.circle(x, y, r, tint, None, op=0.16)
        s.circle(x, y, r, None if tint else "paper", "cellline", 2.2, dash=dashed)
        if mode == "cells":
            for px, py in HEX[:min(7, max(3, round(n / 9)))]:
                cell(x + px, y + py, k)
        else:
            ks = letters.split("、")
            for i, L in enumerate(ks):
                tube(s, x + (i - (len(ks) - 1) / 2) * 22, y - 17, w=14, h=30)

    def arrow(p, q, col, n, left=False):
        (x1, y1), (x2, y2) = p, q
        s.arrow(x1, y1, x2, y2, c=col, sw=4, head=11)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        if left:
            s.star(mx - 30, my, 9, col)
            s.text(mx - 46, my + 7, f"+{n} 個 SNV", "b", "end", "mute" if col == "line2" else col)
        else:
            s.star(mx + 22, my, 9, col)
            s.text(mx + 38, my + 7, f"+{n} 個 SNV", "b", "start", col)

    # root: common ancestor (no sampled cell carries only these)
    s.circle(*root, r, "paper", "cellline", 2.2)
    s.text(root[0] - 48, root[1] - 4 if mode == "cells" else root[1] + 7, "共同祖先", "h", "end")
    if mode == "cells":
        s.text(root[0] - 48, root[1] + 22, "樣本裡 0 顆細胞", "s", "end", "ink2")
    s.text(root[0] + 48, root[1] - 4, "8 株都有的", "s", "start", "ink2")
    s.text(root[0] + 48, root[1] + 20, "7,784 個 SNV", "b", "start", "ink2")
    arrow((root[0] - 26, root[1] + 24), (gH[0] + 18, gH[1] - 31), "line2", 792, left=True)
    arrow((root[0] + 26, root[1] + 24), (g2[0] - 18, g2[1] - 31), RED, 127)
    arrow((g2[0], g2[1] + r), (g3[0], g3[1] - r), PUR, 14)
    arrow((g3[0], g3[1] + r), (g4[0], g4[1] - r), GOLD, 68)
    groups = [(gH, 8, "H", None, "H", True), (g2, 63, 1, RED, "G、A、B", False),
              (g3, 32, 2, PUR, "E、F", False), (g4, 16, 3, GOLD, "C、D", False)]
    for xy, n, k, tint, letters, dashed in groups:
        clone(xy, n, k, tint, letters, dashed)
        x, y = xy
        if mode == "cells":
            s.text(x - 48, y - 4, f"{n} 顆細胞", "h", "end")
            s.text(x - 48, y + 22, f"選殖株 {letters}", "s", "end", "ink2")
        else:
            s.text(x - 48, y + 7, f"選殖株 {letters}", "h", "end")
    if mode == "cells":
        s.star(gH[0] - 30, gH[1] + 58, 8, "line2")
        s.text(gH[0] - 18, gH[1] + 64, "H 專屬，部分支持", "s", "start", "mute")

    # legend (bottom left, as in the 11-11 deck's right column)
    lx, ly = 0, by + 262
    s.text(lx, ly, "每個圓＝一群（一個 clone）", "s", "start", "ink2")
    s.circle(lx + 12, ly + 26, 11, None, "cellline", 2, dash=True)
    s.text(lx + 30, ly + 32, "只靠「沒有 +127」定義", "s", "start", "ink2")
    s.text(lx, ly + 66, "另外 4、31、17 個 SNV 的小分支", "s", "start", "mute")
    s.text(lx, ly + 90, "還沒證實，併在同一群", "s", "start", "mute")


# ---- p3 ref-tree: how the 8 clones build the tree -----------------------------------------

def _icon1(s, xs, ws):
    cw = ws[0]
    # 1 eight clone lines, each grown from one cell
    x = xs[0]
    for i, k in enumerate(LEAVES):
        tube(s, x + 26 + (i % 4) * 36, 50 + (i // 4) * 76, w=16, h=34, label=k)


def _icon2(s, xs, ws):
    cw = ws[0]
    # 2 which clone has which SNV (grid: column = clone, row = SNV)
    x = xs[1]
    rows = ["11111111", "11111111", "01111111", "00000011", "00011111", "00100000"]
    for r, pat in enumerate(rows):
        for c, v in enumerate(pat):
            s.rect(x + 16 + c * 16, 56 + r * 20, 14, 16, "mut" if v == "1" else "on", "line2", r=2, sw=1)
    for c, k in enumerate(LEAVES):
        s.text(x + 23 + c * 16, 188, k, "n", "middle", "mute")


def _icon3(s, xs, ws):
    cw = ws[0]
    # 3 drop unreliable calls
    x = xs[2]
    funnel(s, x + 66, 48)


def _icon4(s, xs, ws):
    cw = ws[0]
    # 4 sort by how many clones carry the SNV
    x = xs[3]
    groups = [(8, "ink", "7,784"), (4, "mut", "1,203"), (1, "panel3", "3,593")]
    for r, (n, col, num) in enumerate(groups):
        y = 60 + r * 44
        for c in range(8):
            s.circle(x + 12 + c * 10, y, 4, col if c < n else "on", "line2", 1.2)
        s.text(x + cw - 10, y + 7, num, "n", "end", "ink" if r < 2 else "mute")
    s.text(x + 12, 184, "1 株才有：不用", "s", "start", "mute")


def _icon5(s, xs, ws):
    cw = ws[0]
    # 5 a clone "lacks" the SNV only because that stretch of chromosome was lost -> do not count it
    x, cw = xs[4], ws[4]
    s.text(x + 50, 30, "同一個突變，三株：", "s", "start", "ink2")
    rows5 = [("A", "has", "有"), ("B", "lost", "不用"), ("C", "none", "真的沒有")]
    for r, (k, kind, lab) in enumerate(rows5):
        y = 70 + r * 50
        s.text(x + 20, y + 7, k, "b", "middle")
        if kind == "lost":
            s.bar(x + 36, y - 8, 28, "panel3", h=16)
            s.rect(x + 66, y - 8, 24, 16, None, "mut", r=3, dash=True, sw=2)
            s.bar(x + 92, y - 8, 18, "panel3", h=16)
        else:
            s.bar(x + 36, y - 8, 74, "panel3", h=16)
        if kind == "has":
            s.star(x + 78, y, 10, "mut")
        mark(s, x + 128, y, kind != "lost", r=8)
        s.text(x + 142, y + 7, lab, "s", "start", "mut" if kind == "lost" else "ink2")


def _icon6(s, xs, ws):
    cw = ws[0]
    # 6 arrange into one tree: groups of clones must nest or stay apart; crossing groups are set aside
    x, cw = xs[5], ws[5]

    def half(x0, letters, groups, ok, label):
        lx = [x0 + 14 + i * 26 for i in range(len(letters))]
        for i, k in enumerate(letters):
            s.text(lx[i], 186, k, "b", "middle", "ink2")
        for i, j, y, c, dash in groups:
            s.path(f"M{lx[i] - 8} {y + 12} L{lx[i] - 8} {y} L{lx[j] + 8} {y} L{lx[j] + 8} {y + 12}", c, 4, dash=dash)
        mid = (lx[0] + lx[-1]) / 2
        mark(s, mid - 26, 66, ok, r=9)
        s.text(mid - 10, 73, label, "s", "start", "c4" if ok else "mut")
    half(x + 12, "EFCD", [(0, 3, 112, PUR, False), (2, 3, 146, GOLD, False)], True, "包住")
    s.line(x + cw / 2, 54, x + cw / 2, 190, "line2", 1.5, dash=True)
    half(x + cw / 2 + 4, "ABEF", [(1, 2, 112, "mut", True), (2, 3, 146, "ink2", False)], False, "交叉")


_icons = [_icon1, _icon2, _icon3, _icon4, _icon5, _icon6]




STEPS = [
    ("8 株各自定序",
     ["第 14、19 代各挑一顆細胞，", "養成 8 株，各自定序"],
     ["一株來自一顆細胞，株內一致，", "才分得清有或沒有"]),
    ("列出每株的突變",
     ["找出每株的體細胞 SNV，", "排成「有／沒有」表"],
     ["共有同一批突變的株是近親；", "這張表是排樹的原料"]),
    ("去掉不可靠的",
     ["VAF 太低判不出有沒有、", "或品質分數低：先放旁邊"],
     ["弱訊號造成假的有／沒有；", "矛盾的共有突變 48% → 13%"]),
    ("依幾株有分類",
     ["8 株都有 7,784 個＝共同祖先；", "2–7 株有 1,203 個"],
     ["只有「共有」的突變，", "才能說明誰和誰是近親"]),
    ("排除假的「沒有」",
     ["某株「沒有」，但那段染色體", "少了一份：這個突變不用"],
     ["「沒有」可能是後來丟掉的；", "只留乾淨的 301 個"]),
    ("排成一棵樹",
     ["挑一組不交叉的分支，", "放進最多突變：261 個"],
     ["演化樹的分支只能包住或分開，", "交叉的兩組不會同時成立"]),
]


STEP_WHY = ["一株一顆細胞：有或沒有分得清", "共有同一批突變的株＝近親", "弱訊號會造成假的有／沒有",
            "只有共有的突變能看出近親", "丟了一段染色體 ≠ 較晚分出", "分支只能包住或分開，不能交叉"]


def ref_steps():
    """p3 (user 11-16: 80 % picture, 20 % words): each step = big icon + title + one purpose line."""
    s = S("ref-steps", 1200, 528)
    W, G, CH = 389, 16, 256
    for k, (title, _did, _why) in enumerate(STEPS):
        cx, cy = (k % 3) * (W + G), (k // 3) * (CH + G)
        s.rect(cx, cy, W, CH, "panel", None, r=12)
        s.circle(cx + 22, cy + 24, 15, "ink2")
        s.text(cx + 22, cy + 31, str(k + 1), "b", "middle", "on")
        s.text(cx + 46, cy + 32, title, "h")
        sub = S("tmp", 1200, 200)
        w0 = 240 if k >= 4 else 160
        icon_only(sub, k, w0)
        items = [i for i in sub.items if "同一個突變" not in i]   # step 5's caption would hit the card title
        sc = 1.0 if k >= 4 else 1.05
        s.raw(f'<g transform="translate({cx + W / 2 - w0 * sc / 2:.1f} {cy + 46 - 30 * sc:.1f}) scale({sc})">' + "".join(items) + "</g>")
        s.text(cx + W / 2, cy + CH - 18, "目的：" + STEP_WHY[k], "s", "middle", "c4")
    for k in (0, 1, 3, 4):   # arrows between cards in a row
        cx, cy = (k % 3) * (W + G), (k // 3) * (CH + G)
        s.poly([(cx + W + 2, cy + 120), (cx + W + 13, cy + 128), (cx + W + 2, cy + 136)], "ink2")

    notes = ("這頁一步一步說明 HG008 參考樹怎麼建、每步為什麼要做。"
             "一，各挑一顆細胞養成 8 株再定序，株內突變一致，才分得清有或沒有。"
             "二，把每株的突變排成有或沒有的表，這是排樹的原料。"
             "三，判不出有沒有、或品質低的先放旁邊；不然將近一半的共有突變會和樹矛盾。"
             "四，8 株都有的是共同祖先，只有部分株共有的，才說明誰和誰是近親。"
             "五，某株沒有，是因為那段染色體後來丟了，就不能當成它較晚分出來，所以不用。"
             "六，挑不交叉的分支排成樹，因為分支只能包住或分開。下一頁看排出來的樹。")
    write_page("ref-steps", page("ref-steps", "HG008 參考樹分六步建：先確認每株可靠的突變，再排成不交叉的分支", s, notes=notes))
    return notes


def icon_only(s, k, cw):
    """Draw step k's icon at x = 0 (copied from step_icons, one step at a time)."""
    xs = [0] * 6
    ws = [cw] * 6
    _icons[k](s, xs, ws)


def ref_tree():
    s = S("ref-tree", 1200, H - 272)
    # bottom: the tree as drawn in the 11-11 deck (clone lines inside each circle)
    by = 0
    clone_tree(s, by, "clones")

    # bottom right: is it stable?
    rx = 820
    s.rect(rx, by, 1200 - rx, H - 272 - by, "on", "line2", r=12, sw=2)
    s.text(rx + 18, by + 34, "穩不穩？", "h")
    tag(s, 1200 - 112, by + 34, "實際結果", "real")
    dice(s, rx + 18, by + 58, 32)
    s.text(rx + 62, by + 82, "突變隨機重選 1,000 次", "s")
    mark(s, rx + 30, by + 128, True)
    s.text(rx + 48, by + 134, "5 個分支每次都在", "b", "start", "c4")
    mark(s, rx + 30, by + 180, True)
    s.text(rx + 48, by + 186, "換 5 種門檻：樹一樣", "b", "start", "c4")
    mark(s, rx + 30, by + 240, False)
    s.text(rx + 48, by + 246, "不能證明樹是對的", "b", "start", "mut")
    s.arrow(rx + 48, by + 290, rx + 88, by + 290, c="ink2", sw=3, head=10)
    s.text(rx + 98, by + 296, "下一頁：用單細胞檢查", "s", "start", "ink2")

    notes = ("這頁要看的是：照上一頁六步排出來的樹，而且很穩。"
             "最上面是共同祖先，8 株都有的 7,784 個 SNV。往右下多了 127 個 SNV 是選殖株 G、A、B，再多 14 個是 E、F，再多 68 個是 C、D；左下的 H 只靠沒有那 127 個來定義，用虛線畫。每個圓是一群株。"
             "右邊檢查穩不穩：把突變隨機重選 1,000 次再排，5 個分支每次都在；換 5 種過濾門檻，樹也一樣。"
             "但這只說明樹不是少數突變撐起來的，不能證明樹是對的，下一頁用單細胞檢查。")
    write_page("ref-tree", page("ref-tree", "8 株選殖株依共有突變排出演化樹，隨機重選 1,000 次都一樣",
                                s, notes=notes))
    return notes


# ---- p4 ref-check: single cells check the branches ----------------------------------------

def _sc1(s, xs, cw):
    # 1 119 single cells, same batch as the bulk
    x = xs[0]
    for i in range(119):
        s.circle(x + 30 + (i % 17) * 13.5, 56 + (i // 17) * 17, 5.5, "on", "cellline", 1.2)
    s.text(x + cw / 2, 184, "各自定序", "s", "middle", "ink2")



def _sc2(s, xs, cw):
    # 2 (user 11-16: draw it as a tree) the branch mutations arise once, in one ancestral cell, and are passed
    # on: its descendants carry all of them, the other lineage none (sc_check README: carriers 0.93-0.99,
    # non-carriers 0.00). Schematic.
    x = xs[1]
    root, L, R = (x + 141, 46), (x + 66, 104), (x + 216, 104)
    kids = [(L, (x + 38, 160), False), (L, (x + 94, 160), False), (R, (x + 188, 160), True), (R, (x + 244, 160), True)]
    s.line(root[0], root[1], L[0], L[1], "ink2", 3)
    s.line(root[0], root[1], R[0], R[1], "ink2", 3)
    for p, q, _ in kids:
        s.line(p[0], p[1], q[0], q[1], "ink2", 2.5)
    s.star(x + 190, 70, 9, RED)
    s.text(x + 204, 66, "＋127 個", "s", "start", RED)
    s.cell(*root, r=16, fill="on")
    s.text(root[0] - 24, root[1] + 6, "祖先", "s", "end", "ink2")
    s.cell(*L, r=16, fill="on")
    s.cell(*R, r=16, fill="on", stars=[RED, RED, RED])
    for _, q, has in kids:
        s.cell(*q, r=15, fill="on", stars=[RED, RED, RED] if has else [])
    s.text(x + 66, 196, "全無", "s", "middle", "ink2")
    s.text(x + 216, 196, "全有", "s", "middle", RED)


def _sc3(s, xs, cw):
    # 3 (user 11-16: draw it as a tree too) carrier or not: one real cell, SC170, checked branch by branch down
    # the tree. Its rate on the common-ancestor SNVs (6,936 / 7,784 = 89 %) is the baseline; green 127-branch
    # 115 / 127 = 91 % -> carries; purple 14-branch 0 / 14 -> does not; so it sits in the G A B group.
    # Source: lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/cell_sensitivity.tsv, cell_by_branch.tsv (rel x sensitivity).
    x = xs[2]
    sx = x + 34                       # the tree's spine
    root, mid, low = (sx, 50), (sx, 136), (sx, 190)
    s.line(sx, root[1] + 12, sx, mid[1] - 16, RED, 4)
    s.line(sx, mid[1] + 16, sx, low[1], PUR, 4, dash=True)
    s.circle(*root, 12, "on", "cellline", 2)
    s.cell(*mid, r=16, fill="on", stars=[RED, RED, RED])
    # user 11-16: still unclear -> say outright that the ancestor rate is this cell's own yardstick; fewer marks.
    # user 11-16: name the common-ancestor clone and the cell (SC170).
    tx, px, wx = x + 64, x + 186, x + 240     # label, percentage, verdict columns
    s.text(tx, root[1] + 6, "共同祖先", "b", "start", "ink")
    s.text(px, root[1] + 6, "89%", "b", "start", "ink")
    s.text(tx, root[1] + 28, "＝SC170 的抓取率", "s", "start", "ink2")
    s.text(tx, 108, "＋127 個", "b", "start", RED)
    s.text(px, 108, "91%", "b", "start", "ink2")
    s.text(wx, 108, "有", "b", "start", "c4")
    s.text(tx, mid[1] + 6, "SC170 在這（G、A、B）", "s", "start", "ink")
    s.text(tx, 174, "＋14 個", "b", "start", PUR)
    s.text(px, 174, "0%", "b", "start", "ink2")
    s.text(wx, 174, "沒有", "b", "start", "mut")
    tag(s, x + cw - 108, 30, "實際例子", "real")



def _sc4(s, xs, cw):
    # 4 nested: every inner carrier also carries the outer branch
    x = xs[3]
    for (c, n, cx, cy, rx_, ry) in [(RED, "111 顆", 140, 112, 122, 70), (PUR, "48 顆", 166, 124, 86, 50),
                                    (GOLD, "16 顆", 186, 134, 44, 28)]:
        s.raw(f'<ellipse cx="{x + cx}" cy="{cy}" rx="{rx_}" ry="{ry}" style="fill:none;stroke:{_hex(c)};stroke-width:3"/>')
    s.text(x + 46, 119, "111", "b", "middle", RED)
    s.text(x + 116, 131, "48", "b", "middle", PUR)
    s.text(x + 186, 141, "16", "b", "middle", GOLD)


_sc_icons = [_sc1, _sc2, _sc3, _sc4]

SC_STEPS = [   # user 11-16: 80 % picture, 20 % words -> title + two short purpose lines
    ("119 顆細胞各自定序", ["和建樹的 8 株", "不同路線：獨立檢查"]),
    ("看分支突變是否一起出現", ["突變在一個祖先產生，", "後代全有、旁支全無", "實際：兩極分開"]),
    ("判斷帶不帶", ["先量這顆細胞", "的抓取率；", "分支和它差不多＝有"]),
    ("檢查一層套一層", ["內層必在外層裡", "違反 0 顆"]),
]


def ref_sc_steps():
    """p5 (user 11-16): the single-cell check in four steps; big pictures, few words; no tree."""
    s = S("ref-sc-steps", 1200, 560)
    W, G, CH = 592, 16, 272
    for k, (title, why) in enumerate(SC_STEPS):
        cx, cy = (k % 2) * (W + G), (k // 2) * (CH + G)
        s.rect(cx, cy, W, CH, "panel", None, r=12)
        s.circle(cx + 22, cy + 26, 15, "ink2")
        s.text(cx + 22, cy + 33, str(k + 1), "b", "middle", "on")
        s.text(cx + 46, cy + 34, title, "h")
        sub = S("tmp", 1200, 200)
        _sc_icons[k](sub, [0] * 4, 282)
        sc = 1.3
        s.raw(f'<g transform="translate({cx + 8:.1f} {cy + 50 - 30 * sc:.1f}) scale({sc})">' + "".join(sub.items) + "</g>")
        if k == 1:   # the picture is a schematic of the real all-or-none pattern
            tag(s, cx + W - 80, cy + 34, "示意", "demo")
        tx = cx + 396
        s.line(tx - 14, cy + 70, tx - 14, cy + CH - 24, "line2", 1.5, dash=True)
        s.text(tx, cy + 120, "目的", "s", "start", "c4")
        for j, t in enumerate(why):
            s.text(tx, cy + 152 + j * 30, t, "s", "start", "ink")
    for row in (0, 1):
        y = row * (CH + G) + CH / 2
        s.poly([(W + 2, y - 8), (W + 13, y), (W + 2, y + 8)], "ink2")

    notes = ("這頁看單細胞怎麼檢查參考樹，一共四步。"
             "一，119 顆細胞和 bulk 同一批，跟建樹的 8 株不同路線，所以能獨立檢查。"
             "二，看同一分支的突變是不是一起出現：這 127 個突變在一個祖先細胞產生，它的後代全都帶著，另一支的細胞全都沒有。所以每顆細胞應該全有或全無。實際結果就是兩極分開。"
             "三，單細胞會漏抓，有也只抓得到九成左右，所以先量這顆細胞自己的抓取率：每顆細胞都一定有共同祖先的突變，SC170 抓到 89%。再看分支：127 個的綠色分支抓到 91%，和 89% 差不多，算有；14 個的紫色分支 0%，算沒有。所以 SC170 落在 G、A、B 這一群。"
             "四，帶內層的細胞一定也帶外層，111、48、16 顆一層套一層，沒有違反。下一頁把結果畫回樹上。")
    write_page("ref-sc-steps", page("ref-sc-steps", "單細胞分四步檢查參考樹：帶不帶分支突變、是否一層套一層", s, notes=notes))
    return notes


CELLS = [("共同祖先", 0, "panel3"), ("H", 8, "line2"), ("G、A、B", 63, RED), ("E、F", 32, PUR), ("C、D", 16, GOLD)]


def ref_check():
    """p6 (user 11-16: draw the tree): the 11-11 deck's tree with the cells inside each circle; what it proves."""
    s = S("ref-check", 1200, 388)
    clone_tree(s, 0, "cells")
    rx = 820
    s.rect(rx, 0, 1200 - rx, 388, "on", "line2", r=12, sw=2)
    tag(s, 1200 - 112, 34, "實際結果", "real")
    items = [(True, "三層分支在細胞裡真的有"), (True, "一層套一層：違反 0 顆"),
             (False, "末端小分支沒驗證"), (False, "參考樹，不是真值")]
    for i, (ok, txt) in enumerate(items):
        y = 88 + i * 56
        mark(s, rx + 30, y - 6, ok)
        s.text(rx + 48, y, txt, "b", "start", "c4" if ok else "mut")
    s.rect(rx + 14, 300, 1200 - rx - 28, 74, "hl", None, r=10)
    s.text((rx + 1200) / 2, 330, "三層主結構可當", "b", "middle")
    s.text((rx + 1200) / 2, 360, "bulk 重建的驗證標準", "b", "middle")

    notes = ("這頁把單細胞的結果畫回演化樹上。每個圓裡是落在這一群的細胞，星星是它帶的分支突變。"
             "共同祖先這一群沒有細胞；H 8 顆，只靠沒有那 127 個突變來定義；G、A、B 63 顆；E、F 32 顆；C、D 16 顆，合起來 119 顆。"
             "右邊：三層分支在細胞裡真的有，一層套一層，沒有細胞違反。但末端小分支沒驗證，而且這是細胞株的參考樹，不是真值。"
             "所以三層主結構可以當 bulk 重建的驗證標準。接著看 HP 比例怎麼設。")
    write_page("ref-check", page("ref-check", "119 顆單細胞帶著樹上三層分支的突變，所以這棵樹可當驗證標準", s, notes=notes))
    return notes


def _hex(c):
    from slidekit import COLORS
    return COLORS.get(c, c)


if __name__ == "__main__":
    for f in [globals()[n] for n in (sys.argv[1:] or ['ref_steps', 'ref_sc_steps', 'ref_check'])]:
        n = f()
        print(f.__name__, "notes", len(n), "chars")
