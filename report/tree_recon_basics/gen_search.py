"""Page 6 (search): CCF is uncertain, so tools explore many legal trees (slow); a second sample removes
trees, but real data usually has one sample and the user is left with several legal trees.

2026-11-21 user: drop the "true tree removed" panel (repo has no direct evidence for it); add the search
time the papers report; add that real data rarely gives several samples and users cannot tell which tree is right.

Times (paper statements):
  PhyClone benchmark: each method allowed 48 h wall-clock per trial      M01 fulltext.md:319-321
  PhyloWGS: over an order of magnitude more time than other methods      M01 fulltext.md:420-423
  CONIPHER: completes in under 1.5 h on average                          PubMed abstract, PMID 38017136
Example CCFs (示意): sample 1 1.0/0.6/0.3; sample 2 (estimated) 1.0/0.7/0.5 -> branching 1.2 > 1.0 removed.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 548
s = S("search", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


def panel(x, w, n, title):
    s.rect(x, 0, w, H, "panel", r=12)
    badge(x + 26, 30, n)
    s.text(x + 50, 38, title, "h")


def linear(x, y, r=12, gap=38, op=None):
    pts = [(x, y), (x, y + gap), (x, y + 2 * gap)]
    s.line(*pts[0], *pts[2], "line2", 3, op=op)
    for p, c in zip(pts, (1, 2, 3)):
        s.circle(*p, r, COL[c], "cellline", 1.5, op=op)


def branch(x, y, r=12, dx=28, gap=60, op=None):
    a, b, c = (x, y), (x - dx, y + gap), (x + dx, y + gap)
    s.line(*a, *b, "line2", 3, op=op)
    s.line(*a, *c, "line2", 3, op=op)
    for p, k in zip((a, b, c), (1, 2, 3)):
        s.circle(*p, r, COL[k], "cellline", 1.5, op=op)


def check(x, y):
    s.path(f"M{x - 10} {y} l7 8 l14 -17", "c4", 4)


def dice(x, y, r=14):
    s.rect(x - r, y - r, 2 * r, 2 * r, "on", "ink2", r=5, sw=2)
    for dx, dy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
        s.circle(x + dx * r, y + dy * r, 2.8, "ink2")


def doc(x, y, label, dash=False, w=46, h=58):
    s.rect(x, y, w, h, None if dash else "on", "cellline", r=5, sw=2, dash=dash)
    if not dash:
        for i in range(3):
            s.line(x + 9, y + 18 + i * 12, x + w - 9, y + 18 + i * 12, "line2", 2.5)
    s.text(x + w / 2, y + h + 24, label, "s", "middle", "ink2" if dash else "ink")


P1, GAP = 560, 40
P2X = P1 + GAP
P2 = W - P2X

# 1. explore many trees, slowly --------------------------------------------------------------------
panel(0, P1, 1, "CCF 不準 → 花大量時間探索樹")
for k in range(6):
    tx = 110 + (k % 3) * 170
    ty = 100 + (k // 3) * 150
    if k % 2 == 0:
        linear(tx, ty, 14, 42)
    else:
        branch(tx, ty, 14, 34, 72)
dice(120, 440, 18)
s.path("M168 440 a28 28 0 1 1 9 21", "ink2", 3.5)
s.poly([(177, 463), (165, 454), (182, 449)], "ink2")
s.text(236, 432, "隨機改樹、反覆檢查", "t", "start", "ink")
s.text(236, 462, "保留合法的樹，很花時間", "s")
s.arrow(P1 + 6, H / 2, P2X - 6, H / 2, c="ink2", sw=3)

# 2. more samples remove trees; but real data ------------------------------------------------------
x = P2X
panel(x, P2, 2, "多樣本：刪掉不合法的樹")
s.text(x + 24, 86, "樣本 1：1.0、0.6、0.3 → 兩棵都合法", "s")
s.text(x + 24, 114, "樣本 2（估計）：1.0、0.7、0.5", "s", "start", "ink")
linear(x + 150, 150, 12, 34)
check(x + 186, 190)
s.text(x + 150, 250, "直線樹 留下", "s", "middle", "c4")
branch(x + 420, 150, 12, 32, 64, op=.35)
s.xmark(x + 420, 184, 26, "mut", 5)
s.text(x + 420, 250, "分支樹 刪掉（0.7＋0.5＞1.0）", "s", "middle", "mut")
s.line(x + 20, 278, x + P2 - 20, 278, "line", 2)
s.text(x + 24, 312, "但是真實資料：", "b", "start", "ink")
# limit a: one sample
doc(x + 66, 336, "樣本 1")
doc(x + 136, 336, "樣本 2", dash=True)
s.xmark(x + 159, 365, 14, "mut", 4)
s.text(x + 112, 450, "通常只有 1 份樣本", "s", "middle", "ink")
s.text(x + 112, 476, "沒辦法這樣刪樹", "s", "middle", "mut")
# limit b: user confused
linear(x + 300, 340, 10, 30)
s.text(x + 350, 380, "?", "big", "middle", "mut")
branch(x + 410, 340, 10, 24, 50)
s.text(x + 470, 380, "?", "big", "middle", "mut")
s.person(x + 520, 336, 66)
s.text(x + 410, 450, "留下多棵合法樹", "s", "middle", "ink")
s.text(x + 410, 476, "使用者不知道哪棵是真的", "s", "middle", "mut")
tag(s, W - 70, 30, "示意", "demo")

TITLE = "CCF 估不準：花時間探索合法樹，多樣本才能刪樹"
NOTES = ("這頁要看的是：因為每個 SNV 的 CCF 都估不準，建樹軟體只能花很多時間探索可能的樹，再靠多個樣本刪掉不合法的樹。"
         "左邊：軟體隨機改樹、反覆檢查，保留合法的樹，這很花時間。"
         "右邊上面：只有樣本 1 時，CCF 是 1.0、0.6、0.3，直線樹和分支樹都合法。加入樣本 2，估計的 CCF 是 1.0、0.7、0.5，"
         "分支樹兩個子 clone 加起來超過 1.0，被刪掉，只留直線樹。"
         "右邊下面是真實資料的限制：通常只有一份樣本，沒辦法這樣刪樹；結果留下好幾棵都合法的樹，使用者不知道哪一棵才是真的。")

write_page("search", page("search", TITLE, s, notes=NOTES))
