"""12-09 deck page 11 (partial-check): the reference tree checks only 6 of PyClone's 12 groups (patient 2).

User 2026-12-08: 「幫我把剛剛發現的pyclone的12群的局部驗證問題，給一樣視覺化到報告中，只有圖案表示，不要過多文字」.
Sketch agreed by the user: BRIEF.md section of page 11 (partial-check).
Numbers (re-analysis of McPherson 2016 patient 2; Table S16 de-duplicated by position, Table S18 single-nucleus sites):
  - 6 groups with single-nucleus sites: a=21, b=6, c=3, d=42, e=11, f=38 SNVs (PyClone ids 1,4,5,8,9,11).
  - 6 groups without: 3, 1, 1, 1, 1, 1 SNVs (PyClone ids 10, 2, 6, 7, 12, 13). 12 groups, 129 SNVs.
Group colors, letters and tree shape repeat page 10 (gen_mcpherson_tree.py); not imported because importing rewrites page 10.
Icons (ICONS.md): magnifier, check / cross, tree nodes, flow arrows. Pill: 再分析.
"""
import math

from slidekit import S, page, write_page, tag, lib, SIZES, COLORS

GROUPS = [1, 4, 5, 8, 9, 11]
LETTER = dict(zip(GROUPS, "abcdef"))
GCOL = {1: "#2E8F6E", 4: "#7448B5", 5: "#B8860B", 8: "#1C8AA8", 9: "#B03A6F", 11: "#7A5233"}
for g, c in GCOL.items():
    COLORS[f"g{g}"] = c
COLORS["gray"] = "#BCC7C0"

COLORED = [(1, 21), (4, 6), (5, 3), (8, 42), (9, 11), (11, 38)]
GRAY = [3, 1, 1, 1, 1, 1]
assert sum(n for _, n in COLORED) + sum(GRAY) == 129

W, H = 1200, 510
s = S("partial-check", W, H)


def side(n):
    """Square side: area proportional to SNV count, with a floor so 1 SNV stays visible."""
    return 56  # user 2026-12-08: all blocks same size, no counts


def gchip(x, y, g, w=32, h=28, gain=True, text=None):
    t = text or LETTER[g]
    if gain:
        s.rect(x - w / 2, y - h / 2, w, h, f"g{g}", None, r=7)
        s.text(x, y + 7, t, "b", "middle", "on")
    else:
        s.rect(x - w / 2, y - h / 2, w, h, "on", f"g{g}", r=7, sw=2.5, dash=True)
        s.text(x, y + 7, t, "b", "middle", f"g{g}")


def magnifier(x, y, r=15):
    s.circle(x, y, r, "on", "ink2", 3.5)
    s.star(x, y, 9, "mut")
    s.line(x + r * .7, y + r * .7, x + r * 1.6, y + r * 1.6, "ink2", 5)


# pill + box ---------------------------------------------------------------------------------------------------
tw = lib.width("再分析", SIZES["s"]) + 24
tag(s, W - 8 - tw, 24, "再分析", kind="infer")
BX0, BY0, BX1, BY1 = 20, 40, 1180, 252
s.rect(BX0, BY0, BX1 - BX0, BY1 - BY0, "on", "line2", r=14, sw=2.5)
s.rect(BX0, BY0, 6, BY1 - BY0, "c5", None, r=2)
s.text(BX0 + 22, BY0 - 12, "PyClone（bulk）：12 群", "h", "start", "ink")

BASE, GAP = 212, 18


def row(x0, items):
    """Squares bottom-aligned on BASE; returns (x_start, x_end)."""
    x = x0
    for col, n, lab in items:
        a = side(n)
        if col:
            s.rect(x, BASE - a, a, a, col, None, r=5)
            s.text(x + a / 2, BASE - a / 2 + 7, lab, "b", "middle", "on")
        else:
            s.rect(x, BASE - a, a, a, "gray", "line2", r=4, sw=1.5)
        x += a + GAP
    return x0, x - GAP


cx0, cx1 = row(60, [(f"g{g}", n, LETTER[g]) for g, n in COLORED])
gx0, gx1 = row(720, [(None, n, "") for n in GRAY])
CCX, GCX = (cx0 + cx1) / 2, (gx0 + gx1) / 2
DIV = (cx1 + gx0) / 2
s.line(DIV, BY0 + 24, DIV, BY1 - 20, "line2", 2, dash=True)

# group headers: magnifier + check / cross
HY = 80
hw = lib.width("有單細胞驗證", SIZES["b"])
hx = CCX - (40 + 36 + hw) / 2
magnifier(hx + 14, HY - 8)
s.text(hx + 48, HY, "✓", "big", "start", "c4")
s.text(hx + 80, HY, "有單細胞驗證", "b", "start", "ink")
hw2 = lib.width("沒有單細胞驗證", SIZES["b"])
hx2 = GCX - (36 + hw2) / 2
s.xmark(hx2 + 12, HY - 9, 11, "stdis", 4.5)
s.text(hx2 + 36, HY, "沒有單細胞驗證", "b", "start", "ink")

# arrows down ----------------------------------------------------------------------------------------------------
s.arrow(CCX, BY1 + 6, CCX, 298, c="ink2", sw=3, head=10)
s.arrow(GCX, BY1 + 6, GCX, 298, c="ink2", sw=3, head=10)

# small tree (same shape as page 10) ------------------------------------------------------------------------------
NR = 17
TX = CCX
NODE = {"A": (TX, 322), "B": (TX - 140, 376), "C": (TX + 120, 376),
        "D": (TX + 30, 432), "E": (TX + 210, 432), "F": (TX + 300, 486)}
EDGES = [("A", "B", 9, True, "L"), ("A", "C", 1, True, "R"), ("C", "D", 5, False, "L"),
         ("C", "E", 4, True, "R"), ("E", "F", 11, False, "L")]
for p, q, g, gain, sd in EDGES:
    (x1, y1), (x2, y2) = NODE[p], NODE[q]
    a = math.atan2(y2 - y1, x2 - x1)
    s.line(x1 + NR * math.cos(a), y1 + NR * math.sin(a), x2 - NR * math.cos(a), y2 - NR * math.sin(a),
           "ink2" if gain else "line2", 3, dash=not gain)
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    nx, ny = -math.sin(a), math.cos(a)          # unit normal to the edge
    if (nx < 0) != (sd == "L"):
        nx, ny = -nx, -ny
    gchip(mx + 30 * nx, my + 22 * ny, g, w=36, gain=gain, text=("+" if gain else "−") + LETTER[g])
for L, (x, y) in NODE.items():
    s.circle(x, y, NR, "on", "ink2", 3)
    s.text(x, y + 7, L, "b", "middle", "ink")
s.text(TX - 190, 330, "參考樹", "h", "end", "ink")

# question mark for the gray groups --------------------------------------------------------------------------------
s.text(GCX, 440, "?", "big", "middle", "line2")  # enlarged to 120 px after rendering (below)
s.text(GCX, 488, "不在樹上", "h", "middle", "ink")

TITLE = "參考樹只驗證了 PyClone 12 群中的 6 群"
NOTES = ("這頁接上一頁，一樣是病人 2。"
         "上面大框是 bulk 用 PyClone 分出的 12 群，一個方塊是一群。"
         "左邊彩色 a 到 f 這 6 群，有挑位點進單核定序，所以參考樹只用到這 6 群，就是下面這棵 A 到 F 的樹。"
         "右邊灰色 6 群沒有被單核測到，不在樹上。"
         "所以這棵參考樹是單核驗證過的那一部分，不是 PyClone 完整的分群結果。"
         "群數是我們從論文補充表再分析算出來的。")

html = page("partial-check", TITLE, s, notes=NOTES)
QOLD = f'font-size="{SIZES["big"]}" font-weight="700" fill="{COLORS["line2"]}">?<'
assert html.count(QOLD) == 1
html = html.replace(QOLD, QOLD.replace(f'font-size="{SIZES["big"]}"', 'font-size="120"'))
write_page("partial-check", html)
print("notes chars:", len(NOTES))
