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
PANELS = [(0, 0), (420, 0), (840, 0), (0, 330), (420, 330), (840, 330)]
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
for (ax, ay) in [(362, 145), (782, 145), (362, 475), (782, 475)]:
    s.arrow(ax + 4, ay, ax + 54, ay, None, "ink2", 3, head=12)
s.path("M1020 291 L1020 310 L180 310 L180 318", "ink2", 3)
s.poly([(180, 329), (173, 317), (187, 317)], "ink2")

# 1  the tree from page 16 (top) and the single cells (bottom), two separate inputs ---------------------------
px, py = PANELS[0]
linear_tree(px + 70, px + 180, px + 290, py + 72, 28, 10)
s.line(px + 24, py + 128, px + 336, py + 128, "line2", 2.5, dash=True)
# each cell is a separate individual with its own stars (cold read 2026-11-23: plain grey circles were read as a
# bulk mix); patterns 1 = red, 2 = red+gold, 3 = red+gold+cyan
PAT = [1, 2, 3, 2, 1, 3, 2, 2, 3, 1, 2, 3, 1, 2, 2, 3, 1, 2, 3, 2, 2, 1, 3, 2]
for k, pt in enumerate(PAT):
    row, col = divmod(k, 8)
    cx, cy = px + 44 + col * 39 + (19 if row % 2 else 0), py + 162 + row * 44
    cell(cx, cy, 16, 1.8)
    star_line(cx, cy, [R_, G_, C_][:pt], 4.2, 9)

# 2  zoom into one cell: the red stars every cell should carry; the share it actually shows = how well it sees ---
px, py = PANELS[1]
cell(px + 44, py + 70, 15)
s.line(px + 52, py + 57, px + 160, py + 55, "line2", 2, dash=True)
s.line(px + 50, py + 84, px + 96, py + 205, "line2", 2, dash=True)
CX, CY, CR = px + 196, py + 150, 112
s.circle(CX, CY, CR, "normal", "cellline", 3)
for k in range(8):
    x = CX - 63 + (k % 4) * 42
    y = CY - 24 + (k // 4) * 48
    (star_ghost(x, y, 15) if k in (2, 5) else star(x, y, 15))
# user 2026-11-23: show the share of red stars found (6 of 8) as a number only, one decimal
s.text(px + 20, py + 266, "75.0%", "big", "start", "mut")

# 3  same cell, now the gold stars: found about as often as the red ones -> carries the branch (check);
#    almost none found -> does not carry it (cross). Cyan is judged the same way.
px, py = PANELS[2]
# user 2026-11-23: numbers under each cell. Red line = share of red stars found (3/4); gold line = share of gold
# stars found compared with the threshold taken from red (half of red = carrier, 0.2 x red = non-carrier).
import lib  # noqa: E402


def text_run(cx, y, parts, cls="b", gap=11):
    size = lib.SIZES[cls]
    widths = [lib.width(txt, size) for txt, _ in parts]
    x = cx - (sum(widths) + gap * (len(parts) - 1)) / 2
    for (txt, col), w in zip(parts, widths):
        s.text(x, y, txt, cls, "start", col)
        x += w + gap


for cx, red_ghosts, gold_ghosts, ok in ((px + 92, (0, 2), (1, 3), True), (px + 268, (2,), (0, 1, 2, 3), False)):
    cell(cx, py + 88, 66, 2.5)
    star_line(cx, py + 66, [R_] * 4, 11, 27, ghosts=red_ghosts)
    star_line(cx, py + 110, [G_] * 4, 11, 27, ghosts=gold_ghosts)
    if ok:
        text_run(cx, py + 184, [("50.0%", R_), ("÷", "ink"), ("2", "ink"), ("=", "ink"), ("25.0%", R_)], cls="s", gap=6)
        text_run(cx, py + 218, [("50.0%", G_), ("≥", "ink"), ("25.0%", R_)])
    else:
        text_run(cx, py + 184, [("75.0%", R_), ("÷", "ink"), ("5", "ink"), ("=", "ink"), ("15.0%", R_)], cls="s", gap=6)
        text_run(cx, py + 218, [("0.0%", G_), ("≤", "ink"), ("15.0%", R_)])
    (check if ok else cross)(cx, py + 256, 1.2)
s.line(px + 180, py + 20, px + 180, py + 270, "line2", 2, dash=True)

# 4  every cell goes into the frames of the colours it carries: green = all, purple = gold carriers,
#    pink = cyan carriers (same nesting as page 16 panel 5, now filled with cells)
px, py = PANELS[3]
for x0, y0, x1, y1, col, r in ((px + 14, py + 16, px + 346, py + 274, "c1", 14),
                               (px + 124, py + 30, px + 336, py + 262, "c2", 11),
                               (px + 234, py + 44, px + 326, py + 250, "c6", 9)):
    s.rect(x0, y0, x1 - x0, y1 - y0, col, None, r=r, op=0.13)
    s.rect(x0, y0, x1 - x0, y1 - y0, None, col, r=r, sw=3.2)
for cx, cols in ((px + 68, [R_]), (px + 178, [R_, G_]), (px + 280, [R_, G_, C_])):
    for cy in (py + 82, py + 146, py + 210):
        cell(cx, cy, 25)
        star_line(cx, cy, cols, 6.5, 14)

# 5  nesting check: a cell with cyan but without gold would sit in pink but outside purple (cross, should not
#    happen); the real cells all nest (check). Result in HG008: 0 violations.
px, py = PANELS[4]
s.rect(px + 16, py + 60, 112, 150, "c2", None, r=10, op=0.13)
s.rect(px + 16, py + 60, 112, 150, None, "c2", r=10, sw=3.2)
s.rect(px + 92, py + 92, 82, 86, "c6", None, r=8, op=0.13)
s.rect(px + 92, py + 92, 82, 86, None, "c6", r=8, sw=3.2)
cell(px + 50, py + 135, 24)
star_line(px + 50, py + 135, [R_, G_], 7, 15)
cell(px + 151, py + 135, 21)
star(px + 142, py + 128, 6.5)
star_ghost(px + 160, py + 128, 6.5, G_)
star(px + 151, py + 146, 6.5, c=C_)
cross(px + 92, py + 256, 1.1)
s.line(px + 180, py + 20, px + 180, py + 270, "line2", 2, dash=True)
s.rect(px + 192, py + 60, 152, 150, "c2", None, r=10, op=0.13)
s.rect(px + 192, py + 60, 152, 150, None, "c2", r=10, sw=3.2)
s.rect(px + 262, py + 78, 72, 114, "c6", None, r=8, op=0.13)
s.rect(px + 262, py + 78, 72, 114, None, "c6", r=8, sw=3.2)
cell(px + 227, py + 135, 24)
star_line(px + 227, py + 135, [R_, G_], 7, 15)
cell(px + 298, py + 135, 26)
star_line(px + 298, py + 135, [R_, G_, C_], 6, 13)
check(px + 268, py + 256, 1.1)

# 6  back to the tree: each node has a group of cells hanging above it (supported, check);
#    a terminal branch no cell carries is drawn dashed (not verified)
px, py = PANELS[5]
N1, N2, N3, TY = px + 62, px + 180, px + 298, py + 160
for nx, k in ((N1, 2), (N2, 3), (N3, 3)):
    s.line(nx, TY - 30, nx, py + 98, "line2", 2, dash=True)
    pts = [(nx - 22, py + 74), (nx, py + 74), (nx + 22, py + 74), (nx - 11, py + 52), (nx + 11, py + 52)][:k + 1]
    for (x, y) in pts:
        cell(x, y, 10, 1.6)
        star_line(x, y, [R_, G_, C_][:{N1: 1, N2: 2, N3: 3}[nx]], 2.8, 6)
linear_tree(N1, N2, N3, TY, 27, 10)
# unverified terminal branch: dashed edge and dashed node, no cells
s.line(N3, TY + 27, N3, py + 222, "line2", 3, dash=True)
s.rect(N3 - 20, py + 222, 40, 40, None, "line2", r=6, sw=2.5, dash=True)
check(px + 180, py + 236, 1.1)


def compact(svg):
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:none(?:;stroke-width:[0-9.]+)?"', r'fill="\1"', svg)
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:(#[0-9A-Fa-f]{6});stroke-width:([0-9.]+)"',
                 r'fill="\1" stroke="\2" stroke-width="\3"', svg)
    svg = re.sub(r'(\d)\.0(?=["\s,])', r'\1', svg)
    return svg


NOTES = ("這頁只用圖，講怎麼用 119 顆單細胞檢查上一頁的樹，照箭頭由左上到右下。單細胞只拿來檢查，不拿來建樹；延續上一頁三層的例子。"
         "第一格：上面是上一頁建好的樹，紅星在 main clone，金黃星和藍綠星依序撐出下面兩層。虛線下面是一大群單細胞，和建樹用的 8 株是不同的樣本。"
         "第二格：放大一顆細胞，在它的 VCF 裡查紅星：同位置、同 ALT 有沒有被 call。紅星是每顆細胞都該有的突變，但單細胞定序會漏掉一些，虛線空星就是漏掉的。查到幾成，就是這顆細胞的「眼力」；圖中 8 顆紅星查到 6 顆，眼力 75.0%。HG008 的細胞這個比例在 0.70 到 0.94 之間，中位數 0.873。"
         "第三格：兩顆不同的細胞，上排是紅星、下排是金黃星。程式的規則是：分支的查到比例除以紅星的比例，至少一半算帶，兩成以下算不帶，中間不判定。每顆細胞的眼力不同，所以門檻要用這顆細胞自己的紅星比例來算。左邊細胞紅星 4 顆查到 2 顆，眼力 50.0%，帶的門檻是它的一半，圖上寫成 50.0% ÷ 2 = 25.0%；金黃星查到 50.0%，超過 25.0%，算帶，打勾。右邊細胞紅星 4 顆查到 3 顆，眼力 75.0%，不帶的門檻是它的兩成，圖上寫成 75.0% ÷ 5 = 15.0%；金黃星查到 0.0%，低於 15.0%，算不帶，打叉。兩顆細胞眼力不同，門檻也不同。藍綠星用同樣的方法判斷。"
         "第四格：每顆細胞依帶哪幾種顏色，放進上一頁的三層框：綠框是全部細胞，紫框是帶金黃星的，粉紅框是帶藍綠星的。"
         "第五格：檢查有沒有細胞違反包含關係。左邊：如果有一顆細胞帶藍綠星，卻沒有金黃星，它就會落在粉紅框裡、紫框外面，代表樹的先後順序錯了，打叉。右邊：細胞都乖乖套在框裡，打勾。HG008 的結果：帶內層分支的細胞都帶外層分支，111 顆、48 顆、16 顆三層，違反 0 顆。"
         "第六格：對回樹。每個節點上面掛著一群細胞，代表這一層有單細胞支持。下面虛線那根分支沒有細胞帶，代表沒有驗證到，不代表它不存在。"
         "能證明什麼：主架構三層的先後順序，在另一批細胞上也成立，不是建樹那一批特有的結果。不能證明什麼：末端分支，例如只由兩株組成的分支、某一株接在哪裡，都沒有驗證到；這是培養的細胞株，不等於病人腫瘤的演化路徑。"
         "這是示意圖，星星和細胞的數目是簡化過的。")

n = ORDER.index("hg008-sc") + 1
html = f"""<section id="hg008-sc" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; justify-content:center; padding:64px 128px 150px">
{compact(svg_markup(s, "用 119 顆單細胞檢查 HG008 參考樹：查每顆細胞帶不帶樹上每個分支的 SNV → 以必帶的 SNV 測到的比例當基準 → 判斷帶或不帶 → 依帶哪些分支放進巢狀框 → 檢查沒有違反包含關係 → 主架構有細胞支持，末端分支未驗證"))}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">{escape(DECK_TITLE)}</p>
<p style="font-size:24px; color:#5A6A62">{n} / {len(ORDER)}</p>
</div>
<aside>{escape(NOTES)}</aside>
</section>
"""
write_page("hg008-sc", html)
