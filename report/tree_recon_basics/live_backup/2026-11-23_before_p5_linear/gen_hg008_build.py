"""Page 16 (hg008-build): how the HG008 reference tree was built from the 8 single-cell-derived clones, icons only.

User 2026-11-23: no text and no numbers on the figure (page exception to F-2; footer kept). Layout: 2 rows x 3 panels,
read left to right, then a bend arrow to the second row.
Second version (2026-11-23, user: the first version was unreadable): each panel shows ONE large, concrete action
with at most a few SNVs - big cells with stars, a magnifier and a trash can for the filter, one side-by-side
chromosome comparison, one big tree, and a die with three identical trees for the resampling check.
Steps follow lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/HOW_TREE_WAS_BUILT.md (1)-(6); all panels are a schematic.
Leaf order in the tree: 3E4, SC6, 2D6, 2E6, SC24, SC9, SC14, SC28.
"""
import math
import re
from html import escape

from slidekit import S, svg_markup, write_page, DECK_TITLE, ORDER

W, H = 1200, 620
s = S("hg008-build", W, H)
PW, PH = 360, 290
PANELS = [(0, 0), (420, 0), (840, 0), (0, 330), (420, 330), (840, 330)]


def star(x, y, r, op=None, c="mut"):
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * .45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append((x + rr * math.cos(a), y + rr * math.sin(a)))
    s.poly(pts, c, op=op)


def trash(tx, ty, k=1.0):
    s.rect(tx - 34 * k, ty - 30 * k, 68 * k, 8 * k, "ink2", None, r=3)
    s.rect(tx - 12 * k, ty - 38 * k, 24 * k, 8 * k, None, "ink2", r=3, sw=3 * k)
    s.path(f"M{tx - 28 * k:.1f} {ty - 18 * k:.1f} L{tx - 22 * k:.1f} {ty + 52 * k:.1f} L{tx + 22 * k:.1f} {ty + 52 * k:.1f} "
           f"L{tx + 28 * k:.1f} {ty - 18 * k:.1f} Z", "ink2", 3.5 * k, fill="on")
    for dx in (-11, 0, 11):
        s.line(tx + dx * k, ty - 8 * k, tx + dx * 0.85 * k, ty + 42 * k, "ink2", 3 * k)


def star_ghost(x, y, r, col="#D23A2E"):
    """Where a star would be but is not: dashed outline."""
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * .45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append(f"{x + rr * math.cos(a):.1f},{y + rr * math.sin(a):.1f}")
    s.raw(f'<polygon points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="2" stroke-dasharray="4 3"/>')


def check(x, y, sz=1.0):
    s.path(f"M{x - 9 * sz:.1f} {y:.1f} l{7 * sz:.1f} {8 * sz:.1f} l{14 * sz:.1f} {-17 * sz:.1f}", "stok", 4.5 * sz)


def cross(x, y, sz=1.0):
    s.xmark(x, y - 4 * sz, 9 * sz, "mut", 4.5 * sz)


def cell(x, y, r):
    s.circle(x, y, r, "normal", "cellline", 2)


def chrom_pair(x, y, w, broken=False):
    """HP1 (blue) above HP2 (orange); broken = a piece of HP1 is lost (gap + red dashed box)."""
    h = 9
    s.rect(x, y + 3, w, h, "hp2", None, r=4.5)
    if broken:
        g = w * 0.36
        s.rect(x, y - 3 - h, (w - g) / 2, h, "hp1", None, r=4.5)
        s.rect(x + (w + g) / 2, y - 3 - h, (w - g) / 2, h, "hp1", None, r=4.5)
        s.rect(x + (w - g) / 2 - 3, y - 3 - h - 5, g + 6, h + 10, None, "mut", r=3, dash=True, sw=2.5)
    else:
        s.rect(x, y - 3 - h, w, h, "hp1", None, r=4.5)


for px, py in PANELS:
    s.rect(px, py, PW, PH, "panel", r=12)
for (ax, ay) in [(362, 145), (782, 145), (362, 475), (782, 475)]:
    s.arrow(ax + 4, ay, ax + 54, ay, None, "ink2", 3, head=12)
s.path("M1020 291 L1020 310 L180 310 L180 318", "ink2", 3)
s.poly([(180, 329), (173, 317), (187, 317)], "ink2")

# 1  8 clones, each with its SNVs; a few calls are weak (pale) -------------------------------------------------
px, py = PANELS[0]
# Each clone carries a different set of SNVs, one fixed slot per SNV kind (same slots in the tree leaves):
# top-left = in all 8 (truncal), top-right = in all but 3E4, bottom-left = in SC24/SC9/SC14/SC28, bottom-right = private.
SLOTS = [(-1, -1), (1, -1), (-1, 1), (1, 1)]
CARRY = {0: (0, 3), 1: (0, 1, 3), 2: (0, 1, 3), 3: (0, 1, 3), 4: (0, 1, 2, 3), 5: (0, 1, 2, 3), 6: (0, 1, 2, 3), 7: (0, 1, 2, 3)}
PALE = {1, 6}  # clones with one extra weak call (pale star in the centre)


def clone_stars(x, y, i, d, r, pale=False):
    for k in CARRY[i]:
        sx, sy = SLOTS[k]
        star(x + sx * d, y + sy * d, r)
    if pale and i in PALE:
        star(x, y, r, 0.3)


for i in range(8):
    x, y = px + 60 + (i % 4) * 80, py + 85 + (i // 4) * 120
    cell(x, y, 34)
    clone_stars(x, y, i, 14, 9, pale=True)

# 2  look closely: a clear star stays, a faint star goes to the trash ------------------------------------------
px, py = PANELS[1]
lx, ly = px + 110, py + 130
s.circle(lx, ly, 72, "on", "ink2", 6)
s.line(lx + 51, ly + 51, lx + 92, ly + 92, "ink2", 14)
star(lx - 28, ly, 26)
star(lx + 28, ly, 26, 0.3)
# clear star -> stays
s.arrow(lx + 76, ly - 40, px + 250, py + 72, None, "ink2", 3, head=11)
star(px + 278, py + 70, 22)
check(px + 322, py + 76, 1.2)
# faint star -> trash can
s.arrow(lx + 76, ly + 36, px + 248, py + 190, None, "ink2", 3, head=11)
tx, ty = px + 292, py + 190
trash(tx, ty)
star(tx, ty - 58, 16, 0.3)

# 3  take one SNV, check which of the 8 clones carry it (user 2026-11-23): two kinds only.
#    SNV1 in all 8 -> mutation of the common ancestor (star on the trunk of a small tree);
#    SNV2 in only some -> mutation of a branch (star on one branch). The yellow frame and the private row were dropped.
px, py = PANELS[2]


def clone_circles(cx, y, in_main):
    """Main clone = big green circle (all tumour cells); subclone = purple circle inside it (some cells).
    Same clone colours as pages 3-4 (clone 1 green, clone 2 purple). The star sits where the SNV belongs."""
    s.circle(cx, y, 50, "c1", "c1", 3, op=0.22)
    s.circle(cx, y, 50, None, "c1", 3.5)
    sx, sy = cx + 18, y + 14
    s.circle(sx, sy, 24, "c2", None, op=0.3)
    s.circle(sx, sy, 24, None, "c2", 3.5)
    if in_main:
        star(cx - 22, y - 18, 12)
    else:
        star(sx, sy, 12)


# two columns: left SNV1 (all 8 clones) -> trunk; right SNV2 (only some) -> a branch.
# The 8 clones sit 2 x 4 as in panel 1, so SNV2 lights up the same bottom row as there.
for cx, have, trunk in [(px + 90, range(8), True), (px + 270, (4, 5, 6, 7), False)]:
    star(cx, py + 30, 20)
    s.arrow(cx, py + 54, cx, py + 70, None, "ink2", 3, head=8)
    for i in range(8):
        x, y = cx - 51 + (i % 4) * 34, py + 92 + (i // 4) * 34
        cell(x, y, 14)
        if i in have:
            star(x, y, 9)
    s.arrow(cx, py + 144, cx, py + 168, None, "ink2", 3, head=8)
    clone_circles(cx, py + 226, trunk)
s.line(px + 180, py + 18, px + 180, py + 272, "line2", 2.5, dash=True)

# 4  (user 2026-11-23) one clone lacks the SNV. Zoom into it: left = chromosome intact, the SNV simply never
#    happened there -> keep the SNV; right = the whole chromosome piece is gone (copy number loss) -> delete the SNV.
px, py = PANELS[3]
star(px + 62, py + 50, 20)
s.arrow(px + 88, py + 50, px + 112, py + 50, None, "ink2", 3, head=9)
for i in range(8):
    x, y = px + 134 + (i % 4) * 34, py + 34 + (i // 4) * 32
    cell(x, y, 13)
    if i != 5:
        star(x, y, 8)
qx, qy = px + 168, py + 66  # the clone without the star (bottom row, so the zoom lines start right under it)
s.circle(qx, qy, 19, None, "ink", 2.5, dash=True)
L, Rt, R, Y = (px + 92, py + 160), (px + 268, py + 160), 54, py + 160
for (bx, by) in (L, Rt):
    s.line(qx, qy + 19, bx, by - R, "line2", 2, dash=True)
    s.circle(bx, by, R, "normal", "cellline", 2)
CW2 = 84
# left: both chromosomes whole, the star's place on HP1 is empty (dashed star above it)
s.rect(L[0] - CW2 / 2, Y - 2, CW2, 11, "hp1", None, r=5.5)
s.rect(L[0] - CW2 / 2, Y + 16, CW2, 11, "hp2", None, r=5.5)
s.circle(L[0], Y - 22, 15, "on", None)
star_ghost(L[0], Y - 22, 14)
# right: the HP1 piece is gone entirely (dashed outline inside a red dashed box); HP2 still there
s.rect(Rt[0] - CW2 / 2, Y - 2, CW2, 11, None, "line2", r=5.5, dash=True, sw=2)
s.rect(Rt[0] - CW2 / 2 - 6, Y - 10, CW2 + 12, 27, None, "mut", r=4, dash=True, sw=3)
s.rect(Rt[0] - CW2 / 2, Y + 16, CW2, 11, "hp2", None, r=5.5)
# results: keep the SNV / delete it
s.arrow(L[0], Y + R + 3, L[0], Y + R + 20, None, "ink2", 3, head=8)
star(L[0] - 14, py + 258, 16)
check(L[0] + 26, py + 264, 1.2)
s.arrow(Rt[0], Y + R + 3, Rt[0], Y + R + 14, None, "ink2", 3, head=7)
star(Rt[0] - 34, py + 254, 11)
s.arrow(Rt[0] - 20, py + 254, Rt[0] - 12, py + 254, None, "ink2", 2.5, head=6)
trash(Rt[0] + 8, py + 255, 0.5)

# 5  (user 2026-11-23) start from two clones and their containment, then draw their tree.
#    Clone X carries the green SNV and the purple SNV; clone Y carries only the green one.
#    Green box = clones with the green SNV (both); purple box = clones with the purple SNV (X only), inside the green
#    box -> purple SNV arose later, in a descendant. Tree: green star on the trunk, purple star on X's branch.
#    Old (shared) SNV = red star, new SNV = gold star (user 2026-11-23: stars must not match the frames, and old vs new
#    must stay distinguishable). Frames keep the panel-3 main clone (green) / subclone (purple) colours.
px, py = PANELS[4]
X, Yc = (px + 132, py + 74), (px + 232, py + 74)


def two_stars(x, y, purple, r=11, d=11):
    star(x - (d if purple else 0), y, r)
    if purple:
        star(x + d, y, r, c="c3")


s.rect(px + 70, py + 22, 222, 104, "c1", None, r=14, op=0.15)
s.rect(px + 70, py + 22, 222, 104, None, "c1", r=14, sw=3.5)
s.rect(px + 90, py + 34, 84, 80, "c2", None, r=10, op=0.18)
s.rect(px + 90, py + 34, 84, 80, None, "c2", r=10, sw=3.5)
for (x, y), purple in ((X, True), (Yc, False)):
    cell(x, y, 30)
    two_stars(x, y, purple)
s.arrow(px + 181, py + 132, px + 181, py + 152, None, "ink2", 3, head=9)
# the tree (user 2026-11-23): root = green circle (main clone, carries the old red SNV); the right leaf is dropped;
# one branch carrying the new gold SNV leads down-left to the subclone, drawn as a purple square with both stars.
RC = (px + 181, py + 188)
SQ = (px + 100, py + 254)
s.line(RC[0] - 20, RC[1] + 20, SQ[0] + 20, SQ[1] - 26, "line2", 4)
star((RC[0] - 20 + SQ[0] + 20) / 2, (RC[1] + 20 + SQ[1] - 26) / 2, 11, c="c3")
s.circle(*RC, 30, "c1", None, op=0.22)
s.circle(*RC, 30, None, "c1", 3.5)
star(*RC, 13)
s.rect(SQ[0] - 26, SQ[1] - 26, 52, 52, "c2", None, r=8, op=0.2)
s.rect(SQ[0] - 26, SQ[1] - 26, 52, 52, None, "c2", r=8, sw=3.5)
two_stars(*SQ, True, r=10, d=10)

# 6  (user 2026-11-23) bootstrap, drawn with the panel-5 example: the original tree has 2 old (red) SNVs on the
#    main clone and 3 new (gold) SNVs that make the subclone. Each row draws 5 SNVs at random (some twice, some not
#    at all) and rebuilds the tree. If every gold SNV happens to be missed, the subclone branch disappears -> the
#    tree changes (cross). A branch carried by many SNVs survives almost every draw.
px, py = PANELS[5]
R_, G_ = "mut", "c3"


def small_tree(x, y, has_sub):
    if has_sub:
        s.line(x + 10, y + 8, x + 44, y + 14, "line2", 3)
        star(x + 28, y + 11, 7, c=G_)
        s.rect(x + 44, y + 2, 26, 26, "c2", None, r=5, op=0.2)
        s.rect(x + 44, y + 2, 26, 26, None, "c2", r=5, sw=2.5)
        star(x + 51, y + 15, 5.5)
        star(x + 63, y + 15, 5.5, c=G_)
    s.circle(x, y, 14, "c1", None, op=0.22)
    s.circle(x, y, 14, None, "c1", 2.5)
    star(x, y, 7)


HEX = {R_: "#D23A2E", G_: "#D8A31E"}
ORIG = [R_, R_, G_, G_, G_]


def star_row(y, counts):
    """One column per original SNV (same x as the top row): 0 = not drawn (dashed outline), 2-3 = drawn that many
    times (stacked stars)."""
    for k, (c, n) in enumerate(zip(ORIG, counts)):
        x = px + 72 + k * 28
        if n == 0:
            star_ghost(x, y, 10, HEX[c])
        else:
            for j in range(n):
                star(x, y + (j - (n - 1) / 2) * 15, 10 if n == 1 else 8, c=c)


ROWS6 = [
    (py + 46, [1, 1, 1, 1, 1], None),   # original SNVs and tree
    (py + 146, [1, 0, 2, 1, 1], True),
    (py + 201, [2, 1, 0, 0, 2], True),
    (py + 256, [3, 2, 0, 0, 0], False),  # every gold SNV missed -> no subclone
]
for k, (y, counts, ok) in enumerate(ROWS6):
    star_row(y, counts)
    s.arrow(px + 200, y, px + 222, y, None, "ink2", 3, head=8)
    has_sub = any(n for c, n in zip(ORIG, counts) if c == G_)
    small_tree(px + 244, y - 6, has_sub)
    if ok is True:
        check(px + 342, y + 4, 1.0)
    elif ok is False:
        cross(px + 342, y + 4, 1.0)
# divider between the original (top) and the random redraws (below), with the die on the left of the redraws
s.line(px + 20, py + 96, px + 340, py + 96, "line2", 2.5, dash=True)
dx, dy = px + 30, py + 201
s.rect(dx - 18, dy - 18, 36, 36, "on", "ink", r=6, sw=2.5)
for ox, oy in [(-9, -9), (9, -9), (0, 0), (-9, 9), (9, 9)]:
    s.circle(dx + ox, dy + oy, 3.3, "ink")
s.line(px + 52, py + 120, px + 52, py + 280, "ink2", 2.5)


def compact(svg):
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:none(?:;stroke-width:[0-9.]+)?"', r'fill="\1"', svg)
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:(#[0-9A-Fa-f]{6});stroke-width:([0-9.]+)"',
                 r'fill="\1" stroke="\2" stroke-width="\3"', svg)
    svg = re.sub(r'(\d)\.0(?=["\s,])', r'\1', svg)
    return svg


NOTES = ("這頁只用圖，講 HG008 參考樹怎麼從 8 株單細胞衍生 clone 建出來，照箭頭由左上到右下。"
         "第一格：8 個圓是 8 株 clone，圓裡的紅星是這一株 call 到的 SNV，每株帶的組合不同；左上的星 8 株都有，右上的星除了第一株都有，左下的星只有後四株有，右下的星每株各自不同。中間淡色的星是很弱的 call。"
         "第二格：放大鏡看清楚每顆星，清楚的星留下，淡色的星丟進垃圾桶。"
         "第三格：一次拿一個 SNV，看 8 株中哪幾株有。左邊是 SNV1，8 株全都有，所以它是共同祖先就有的突變，畫在大的綠色圓圈裡，也就是 main clone。右邊是 SNV2，只有下排 4 株有，所以它是某幾株才有的突變，畫在綠色圓圈裡面那個紫色的小圓圈，也就是 subclone。"
         "第四格：拿一個 SNV 看 8 株，下排第二株沒有這顆星，用虛線圈起來。把這株放大看，有兩種可能。左邊：兩條染色體都完整，只是星的位置是空的，代表這株真的沒有發生這個突變，這個 SNV 保留，打勾。右邊：藍色那條染色體的這一整段都不見了，紅色虛線框起來，代表星本來可能有，但跟著這段染色體一起丟了，分不出來，所以這個 SNV 丟進垃圾桶，不拿來建樹。"
         "第五格：先看兩株就好。左邊這株有紅星和金黃色的星，右邊這株只有紅星。紅星是兩株共有的舊突變，金黃色的星是只有左邊這株有的新突變。綠色大框框住帶共有那顆星的株，兩株都在裡面，就像第三格的 main clone；紫色小框框住帶金黃色星的株，只有左邊這株，而且紫框整個在綠框裡面，就像 subclone。被包住，代表金黃色的星是後來才在左邊這株的祖先身上發生的。所以畫成下面的樹：樹根是綠色圓圈，代表 main clone，裡面是紅星；往左下的分支上是金黃色的星，接到紫色方框，代表 subclone，裡面同時有紅星和金黃色的星。8 株也是同樣的做法，一層一層看誰包住誰，就排出整棵樹。"
         "第六格：檢查樹穩不穩。最上面是原本的樹，用第五格的例子：2 個紅色的舊突變在 main clone 綠圈裡，3 個金黃色的新突變撐出 subclone 紫框。下面三列是隨機重新挑 SNV：每次從原本 5 個裡挑 5 次，挑過的可以再挑。每一欄對齊上面原本的那個 SNV：虛線空星代表這次沒挑到，疊在一起的兩三顆代表挑到兩三次。每個 SNV 原本在哪幾株都不變。挑完再建一次樹。前兩列還挑得到金黃色的星，樹和原本一樣，打勾；最後一列剛好一個金黃色的星都沒挑到，subclone 那根分支就消失了，打叉。重複 1,000 次，如果幾乎每次都和原本一樣，代表這根分支不是只靠少數幾個 SNV 撐起來的。HG008 的結果是 5 根分支 1,000 次都在，最弱的那根有 53 次不見。"
         "這是示意圖，星星數是簡化過的，真實數字在前面的報告裡。")

n = ORDER.index("hg008-build") + 1
html = f"""<section id="hg008-build" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; justify-content:center; padding:64px 128px 150px">
{compact(svg_markup(s, "HG008 參考樹的建樹步驟：8 株 clone 的 SNV → 丟掉弱 call → 依幾株共有分類 → 排除染色體丟失造成的缺失 → 依包住或分開的規則排成樹 → 用隨機亂數重建，樹形不變"))}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">{escape(DECK_TITLE)}</p>
<p style="font-size:24px; color:#5A6A62">{n} / {len(ORDER)}</p>
</div>
<aside>{escape(NOTES)}</aside>
</section>
"""
write_page("hg008-build", html)
