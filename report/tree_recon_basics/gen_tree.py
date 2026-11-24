"""Page 4 (tree): page 3's clones ordered by CCF; a linear tree and a branching tree both fit.

Clones from page 3 (示意): clone 1 CCF 1.0, clone 2 0.6, clone 3 0.3. 10 tumour cells:
  linear    : 3 cells carry 1+2+3, 3 carry 1+2, 4 carry 1      (0.3 <= 0.6 <= 1.0)
  branching : 6 cells carry 1+2, 3 carry 1+3, 1 carries 1      (0.6 + 0.3 = 0.9 <= 1.0)
2026-11-21 simplified at the user's request (too crowded): one row, no ordering strip, no count lines.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 520
s = S("tree", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}
CCF = {1: "1.0", 2: "0.6", 3: "0.3"}


def check(x, y):
    s.path(f"M{x - 10} {y} l7 8 l14 -17", "c4", 4)


def edge(a, b, c):
    s.line(*a, *b, "line2", 4)
    s.star((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, 12, COL[c])


def node(p, c, dx=32, a="start", dy=9):
    s.circle(*p, 22, COL[c], "cellline", 1.5)
    s.text(p[0] + dx, p[1] + dy, f"clone {c}  {CCF[c]}", "t", a, COL[c])


def cells(x0, y0, kinds):
    """10 tumour cells, 2 rows of 5; stars = the clones whose SNVs the cell carries."""
    for k, carried in enumerate(kinds):
        cx, cy = x0 + (k % 5) * 54, y0 + (k // 5) * 64
        s.circle(cx, cy, 25, "on", COL[carried[-1]], 4)
        n = len(carried)
        for j, c in enumerate(carried):
            s.star(cx + (j - (n - 1) / 2) * 14, cy, 9, COL[c])


# legend --------------------------------------------------------------------------------------
for j, c in enumerate((1, 2, 3)):
    s.star(20 + j * 190, 22, 11, COL[c])
    s.text(38 + j * 190, 30, f"clone {c} 的 SNV", "t", "start", COL[c])
tag(s, 1110, 30, "示意", "demo")

PW, Y0 = 584, 56
for i, title in enumerate(["直線樹", "分支樹"]):
    x = i * (PW + 32)
    s.rect(x, Y0, PW, H - Y0, "panel", r=12)
    s.text(x + 22, Y0 + 38, title, "h", "start", "ink")
    tx = x + 90 if i == 0 else x + 150
    root = (tx, Y0 + 80)
    s.circle(*root, 14, "normal", "cellline", 1.5)
    s.text(root[0] + 24, root[1] + 7, "正常細胞", "s")
    n1 = (tx, Y0 + 170)
    edge(root, n1, 1)
    if i == 0:
        n2, n3 = (x + 90, Y0 + 260), (x + 90, Y0 + 350)
        edge(n1, n2, 2)
        edge(n2, n3, 3)
        node(n1, 1)
        node(n2, 2)
        node(n3, 3)
        kinds = [(1, 2, 3)] * 3 + [(1, 2)] * 3 + [(1,)] * 4
        verdict = "clone 3 的細胞也帶 clone 2 的 SNV"
    else:
        n2, n3 = (x + 80, Y0 + 280), (x + 220, Y0 + 280)
        edge(n1, n2, 2)
        edge(n1, n3, 3)
        node(n1, 1)
        node(n2, 2, 0, "middle", 52)
        node(n3, 3, 0, "middle", 52)
        kinds = [(1, 2)] * 6 + [(1, 3)] * 3 + [(1,)]
        verdict = "沒有細胞同時帶 clone 2 和 3 的 SNV"
    s.text(x + 448, Y0 + 80, "腫瘤細胞 10 顆", "t", "middle", "ink")
    cells(x + 340, Y0 + 150, kinds)
    check(x + 36, H - 34)
    s.text(x + 58, H - 28, f"合法：{verdict}", "t", "start", "c4")

TITLE = "依 CCF 排樹：直線樹和分支樹都合法"
NOTES = ("這頁要看的是：把上一頁的三個 clone 照 CCF 排成樹，會有兩種都說得通的答案。"
         "CCF 最大的 clone 1 放最上面，因為後代細胞也帶祖先的 SNV。"
         "左邊是直線樹：clone 1、2、3 一個接一個。看右邊 10 顆腫瘤細胞，每顆都帶綠色 clone 1 的 SNV，"
         "6 顆帶紫色 clone 2 的，其中 3 顆再帶黃色 clone 3 的，所以 clone 3 的細胞也帶 clone 2 的 SNV。"
         "右邊是分支樹：clone 2 和 clone 3 都從 clone 1 分出來。6 顆帶 clone 2 的 SNV，另外 3 顆帶 clone 3 的，"
         "沒有細胞同時帶兩者。兩種排法，帶各 clone SNV 的細胞比例都是 10 顆、6 顆、3 顆，和 CCF 對得上，所以都合法。")

write_page("tree", page("tree", TITLE, s, notes=NOTES))
