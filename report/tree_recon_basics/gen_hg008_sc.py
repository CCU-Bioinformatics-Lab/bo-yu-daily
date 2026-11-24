"""Page 17 (hg008-sc): how the 119 single cells check the HG008 reference tree, icons only (same style as page 16).

User 2026-11-23: zero text and no numbers on the figure; panel 6 draws the unverified branch dashed.
Layout: 2 rows x 3 panels, read left to right, bend arrow to the second row. Uses the page-16 three-level example
(red = old SNV, gold = middle, cyan = newest).
Steps follow lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/HOW_TREE_WAS_BUILT.md (7)-(8):
  tools/hg008_sc_tree_check.py:39-90 (truncal detection rate = the cell's sensitivity; branch rate / truncal = rel)
  tools/hg008_sc_clade_test.py:4-15 (rel >= 0.5 carrier, <= 0.2 non-carrier; inner carriers must be outer carriers).
All panels are a schematic.
"""
import math
import re
from html import escape

from slidekit import S, svg_markup, write_page, DECK_TITLE, ORDER

W, H = 1200, 620
s = S("hg008-sc", W, H)
PW, PH = 360, 290
PANELS = [(0, 0), (420, 0), (840, 0), (420, 330)]  # 2026-11-24 user: old steps 2+3 merged; nesting-check step removed
R_, G_, C_ = "mut", "c3", "c5"
HEX = {R_: "#D23A2E", G_: "#D8A31E", C_: "#1E9BB8"}


def star(x, y, r, op=None, c="mut"):
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * .45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append((x + rr * math.cos(a), y + rr * math.sin(a)))
    s.poly(pts, c, op=op)


def star_ghost(x, y, r, c=R_):
    """A star the cell should carry but whose call is missing: dashed outline."""
    pts = []
    for i in range(10):
        rr = r if i % 2 == 0 else r * .45
        a = -math.pi / 2 + i * math.pi / 5
        pts.append(f"{x + rr * math.cos(a):.1f},{y + rr * math.sin(a):.1f}")
    s.raw(f'<polygon points="{" ".join(pts)}" fill="none" stroke="{HEX[c]}" stroke-width="2" stroke-dasharray="4 3"/>')


def check(x, y, sz=1.0):
    s.path(f"M{x - 9 * sz:.1f} {y:.1f} l{7 * sz:.1f} {8 * sz:.1f} l{14 * sz:.1f} {-17 * sz:.1f}", "stok", 4.5 * sz)


def cross(x, y, sz=1.0):
    s.xmark(x, y - 4 * sz, 9 * sz, "mut", 4.5 * sz)


def cell(x, y, r, sw=2):
    s.circle(x, y, r, "normal", "cellline", sw)


def star_line(x, y, cols, r, d=None, ghosts=()):
    """Stars in a row centred on x; indices in ghosts are drawn as dashed outlines."""
    d = d or r * 2.2
    x0 = x - d * (len(cols) - 1) / 2
    for i, c in enumerate(cols):
        if i in ghosts:
            star_ghost(x0 + i * d, y, r, c=c)
        else:
            star(x0 + i * d, y, r, c=c)


def node(kind, x, y, r):
    """Tree nodes as on page 16: green circle (red), purple square (red+gold), pink square (red+gold+cyan)."""
    if kind == 1:
        s.circle(x, y, r, "c1", None, op=0.22)
        s.circle(x, y, r, None, "c1", 3.2)
        star(x, y, r * 0.42)
    else:
        col = "c2" if kind == 2 else "c6"
        s.rect(x - r, y - r, 2 * r, 2 * r, col, None, r=6, op=0.2)
        s.rect(x - r, y - r, 2 * r, 2 * r, None, col, r=6, sw=3.2)
        star_line(x, y, [R_, G_] if kind == 2 else [R_, G_, C_], r * (0.3 if kind == 2 else 0.24))


def linear_tree(x1, x2, x3, y, r, sr):
    s.line(x1 + r, y, x2 - r, y, "line2", 4)
    s.line(x2 + r, y, x3 - r, y, "line2", 4)
    star((x1 + x2) / 2, y - sr - 6, sr, c=G_)
    star((x2 + x3) / 2, y - sr - 6, sr, c=C_)
    node(1, x1, y, r)
    node(2, x2, y, r)
    node(3, x3, y, r)


def bar(x, y, w, frac, c):
    """Horizontal fill bar: grey track, coloured part = share of that colour's stars found in the cell."""
    s.rect(x, y, w, 14, "panel3", None, r=7, op=0.5)
    if frac > 0:
        s.rect(x, y, w * frac, 14, c, None, r=7)


for px, py in PANELS:
    s.rect(px, py, PW, PH, "panel", r=12)
for (ax, ay) in [(362, 145), (782, 145)]:
    s.arrow(ax + 4, ay, ax + 54, ay, None, "ink2", 3, head=12)
s.path("M1020 291 L1020 310 L600 310 L600 318", "ink2", 3)
s.poly([(600, 329), (593, 317), (607, 317)], "ink2")

# 1  the tree from page 16 (top) and the single cells (bottom), two separate inputs ---------------------------
px, py = PANELS[0]
linear_tree(px + 70, px + 180, px + 290, py + 72, 28, 10)
# user 2026-11-24: name the three nodes; step 2 refers to them by these names
for x, lab, col in [(px + 70, "main clone", "c4"), (px + 180, "subclone 1", "c2"), (px + 290, "subclone 2", "c6")]:
    s.text(x, py + 120, lab, "s", "middle", col)
s.line(px + 24, py + 137, px + 336, py + 137, "line2", 2.5, dash=True)
# each cell is a separate individual with its own stars (cold read 2026-11-23: plain grey circles were read as a
# bulk mix); patterns 1 = red, 2 = red+gold, 3 = red+gold+cyan
PAT = [1, 2, 3, 2, 1, 3, 2, 2, 3, 1, 2, 3, 1, 2, 2, 3, 1, 2, 3, 2, 2, 1, 3, 2]
for k, pt in enumerate(PAT):
    row, col = divmod(k, 8)
    cx, cy = px + 44 + col * 39 + (19 if row % 2 else 0), py + 162 + row * 44
    cell(cx, cy, 16, 1.8)
    star_line(cx, cy, [R_, G_, C_][:pt], 4.2, 9)

# 2  (user 2026-11-24: old steps 2 and 3 merged) one cell: baseline = share of main-clone (red) SNVs it shows (80%);
#    half of it = 40% threshold; branch SNVs found >= threshold -> carries the branch (gold 60%, check), else not
#    (cyan 10%, cross). Real rule (tools/hg008_sc_clade_test.py): carrier if branch share / baseline >= 0.5,
#    non-carrier if < 0.2, undecided in between -- the 0.2 part stays in the notes.
px, py = PANELS[1]
cell(px + 48, py + 70, 28)
star(px + 34, py + 64, 7)
star(px + 48, py + 64, 7, c=G_)
star(px + 62, py + 64, 7, c=C_)  # user 2026-11-24: add the cyan (subclone 2) star
s.text(px + 48, py + 122, "一顆細胞", "s", "middle", "ink2")
# user 2026-11-24: show the verdict -- this cell sits in subclone 1 (purple, the middle node of step 1)
s.arrow(px + 48, py + 132, px + 48, py + 150, None, "ink2", 3, head=8)
# user 2026-11-24: the cell is in main clone AND subclone 1 -> purple box inside a green frame, both named
s.rect(px + 8, py + 156, 80, 72, "c1", None, r=10, op=0.18)
s.rect(px + 8, py + 156, 80, 72, None, "c1", r=10, sw=3)
s.rect(px + 26, py + 170, 44, 44, "c2", None, r=6, op=0.22)
s.rect(px + 26, py + 170, 44, 44, None, "c2", r=6, sw=3)
cell(px + 48, py + 192, 14, 1.5)
star(px + 43, py + 192, 4.5)
star(px + 53, py + 192, 4.5, c=G_)
s.text(px + 48, py + 256, "main clone", "s", "middle", "c4")
s.text(px + 48, py + 280, "subclone 1", "s", "middle", "c2")


# user 2026-11-24 (option 1): no "baseline / half / threshold" words on the page; compare bar lengths only.
BX, BW = px + 104, 160


def share_bar(y, col, frac, label, pct, mark=None):
    s.text(BX, y - 14, label, "s", "start", "ink2")
    s.rect(BX, y - 8, BW, 18, "on", "cellline", r=3, sw=1.5)
    s.rect(BX, y - 8, BW * frac, 18, col, None, r=3)
    s.text(BX + BW + 10, y + 8, pct, "b", "start", "ink")
    if mark == "ok":
        check(px + 342, y + 4, 0.8)
    elif mark == "no":
        cross(px + 342, y + 4, 0.8)


share_bar(py + 60, R_, 0.8, "main clone 突變查到", "80%")
share_bar(py + 130, G_, 0.6, "subclone 1 突變查到", "60%", "ok")
share_bar(py + 200, C_, 0.1, "subclone 2 突變查到", "10%", "no")
# dashed guide at the main-clone length, so "about as long" is visible
# user 2026-11-24: threshold line on the subclone bars = half of main clone (80% / 2 = 40%)
for yy in (py + 130, py + 200):
    s.line(BX + BW * 0.4, yy - 10, BX + BW * 0.4, yy + 14, "ink", 3.5)
s.text(BX, py + 232, "門檻 40%＝80% 的一半", "s", "start", "ink")
s.text(BX, py + 258, "高於門檻 → 有", "s", "start", "ink")
s.text(BX, py + 282, "幾乎查不到 → 沒有", "s", "start", "ink")

# 4  every cell goes into the frames of the colours it carries: green = all, purple = gold carriers,
#    pink = cyan carriers (same nesting as page 16 panel 5, now filled with cells)
px, py = PANELS[2]
# user 2026-11-24: title "細胞分類" and the real counts per frame (lab_report/hg008_tree/2026-11-07_hg008_sc_check
# branch_summary: 119 cells; 111 carry the first subclone layer; 48 the next). Frames are nested, so 111 includes 48.
s.text(px + 14, py + 26, "細胞分類", "b", "start", "ink")
for x0, y0, x1, y1, col, r in ((px + 6, py + 38, px + 354, py + 284, "c1", 14),
                               (px + 118, py + 48, px + 348, py + 274, "c2", 11),
                               (px + 232, py + 58, px + 342, py + 264, "c6", 9)):
    s.rect(x0, y0, x1 - x0, y1 - y0, col, None, r=r, op=0.13)
    s.rect(x0, y0, x1 - x0, y1 - y0, None, col, r=r, sw=3.2)
for cx, lab, n, tcol in ((px + 62, "main clone", "119 顆", "c4"), (px + 175, "subclone 1", "111 顆", "c2"),
                         (px + 287, "subclone 2", "48 顆", "c6")):
    s.text(cx, py + 80, lab, "s", "middle", tcol)
    s.text(cx, py + 104, n, "b", "middle", "ink")
for cx, cols in ((px + 62, [R_]), (px + 175, [R_, G_]), (px + 287, [R_, G_, C_])):
    for cy in (py + 140, py + 190, py + 240):
        cell(cx, cy, 20)
        star_line(cx, cy, cols, 5.5, 11)

# 6  back to the tree: each node has a group of cells hanging above it (supported, check);
#    a terminal branch no cell carries is drawn dashed (not verified)
px, py = PANELS[3]
N1, N2, N3, TY = px + 62, px + 180, px + 298, py + 160
for nx, k in ((N1, 2), (N2, 3), (N3, 3)):
    s.line(nx, TY - 30, nx, py + 98, "line2", 2, dash=True)
    pts = [(nx - 22, py + 74), (nx, py + 74), (nx + 22, py + 74), (nx - 11, py + 52), (nx + 11, py + 52)][:k + 1]
    for (x, y) in pts:
        cell(x, y, 10, 1.6)
        star_line(x, y, [R_, G_, C_][:{N1: 1, N2: 2, N3: 3}[nx]], 2.8, 6)
linear_tree(N1, N2, N3, TY, 27, 10)
# (user 2026-11-24: dashed unverified terminal node removed)
check(px + 180, py + 236, 1.1)


def compact(svg):
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:none(?:;stroke-width:[0-9.]+)?"', r'fill="\1"', svg)
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:(#[0-9A-Fa-f]{6});stroke-width:([0-9.]+)"',
                 r'fill="\1" stroke="\2" stroke-width="\3"', svg)
    svg = re.sub(r'(\d)\.0(?=["\s,])', r'\1', svg)
    return svg


NOTES = ("這頁只用圖，講怎麼用 119 顆單細胞檢查上一頁的樹，照箭頭由左上到右下。單細胞只拿來檢查，不拿來建樹；延續上一頁三層的例子。"
         "第一格：上面是上一頁建好的樹，由左到右是 main clone、subclone 1、subclone 2；紅星在 main clone，金黃星撐出 subclone 1，藍綠星撐出 subclone 2。虛線下面是一大群單細胞，和建樹用的 8 株是不同的樣本。"
         "第二格：一顆細胞怎麼判斷它屬於 main clone、subclone 1 還是 subclone 2。單細胞定序像戴了一副會漏看的眼鏡，看什麼都會少一些，所以不看個數，看比例。最上面這條是 main clone 的突變查到 80%。下面兩條上的黑色直線是門檻，80% 的一半，40%。subclone 1 的突變查到 60%，高於門檻，代表這顆細胞在 subclone 1 裡，打勾；subclone 2 的突變只查到 10%，幾乎查不到，代表它不在 subclone 2，打叉。所以左邊這顆細胞在 subclone 1 裡；subclone 1 是 main clone 的後代，所以它也在 main clone 裡，畫成綠框裡的紫框。比例是各自除以自己的位點數：main clone 有 7,784 個位點，subclone 只有一百多個或幾十個，所以只能比比例、不能比個數。程式實際的規則是：subclone 突變的比例至少有 main clone 比例的一半算在裡面，低於兩成算不在，中間不判定。HG008 的細胞 main clone 比例在 0.70 到 0.94 之間，中位數 0.873。"
         "第三格：細胞分類。每顆細胞依第二格的判斷，放進三層框：綠框是 main clone，119 顆全部都在；紫框是 subclone 1，111 顆；粉紅框是 subclone 2，48 顆。框是一層套一層，所以 111 顆裡包含那 48 顆。真實的樹在 subclone 2 下面還有一層 16 顆，這頁沒有畫。"
         "第四格：對回樹。每個節點上面掛著一群細胞，代表這一層有單細胞支持。"
         "能證明什麼：主架構三層的先後順序，在另一批細胞上也成立，不是建樹那一批特有的結果。不能證明什麼：末端的小 subclone，例如只由兩株組成的、某一株接在哪裡，都沒有驗證到；這是培養的細胞株，不等於病人腫瘤的演化路徑。"
         "這是示意圖，星星和細胞的數目是簡化過的。")

n = ORDER.index("hg008-sc") + 1
html = f"""<section id="hg008-sc" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; justify-content:center; padding:64px 128px 150px">
{compact(svg_markup(s, "用 119 顆單細胞檢查 HG008 參考樹：main clone、subclone 1、subclone 2 → 每顆細胞比較 subclone 突變和 main clone 突變查到的比例 → 差不多算在裡面、幾乎查不到算不在 → 放進套疊框 → 主架構有細胞支持"))}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">{escape(DECK_TITLE)}</p>
<p style="font-size:24px; color:#5A6A62">{n} / {len(ORDER)}</p>
</div>
<aside>{escape(NOTES)}</aside>
</section>
"""
write_page("hg008-sc", html)
