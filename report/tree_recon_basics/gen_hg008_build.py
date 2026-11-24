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
PANELS = [(0, 0), (420, 0), (840, 0), (210, 330), (630, 330)]  # 2026-11-24 user: step 6 (bootstrap) removed; bottom row centred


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
for (ax, ay) in [(362, 145), (782, 145), (572, 475)]:
    s.arrow(ax + 4, ay, ax + 54, ay, None, "ink2", 3, head=12)
# user 2026-11-24: the connector now starts under the kept SNV of step 3 (left case, x 932) and carries a pill
# "remaining SNVs are the ones used to build the tree" into step 4.
s.path("M932 291 L932 310 L390 310 L390 318", "ink2", 3)
s.poly([(390, 329), (383, 317), (397, 317)], "ink2")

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
    s.text(x, y + 58, f"第 {i + 1} 株", "s", "middle", "ink")  # user 2026-11-24: label the 8 clones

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
# user 2026-11-24: show the two thresholds simply (tools/hg008_tree_rebuild.py:154-157: any carrier VAF < 0.25, or
# median QUAL of carriers < 20 -> set aside)
s.text(px + 14, py + 264, "留：VAF ≥ 0.25 且 QUAL ≥ 20", "s", "start", "c4")
s.text(px + 14, py + 285, "丟：VAF < 0.25 或 QUAL < 20", "s", "start", "mut")

# 3  take one SNV, check which of the 8 clones carry it (user 2026-11-23): two kinds only.
#    SNV1 in all 8 -> mutation of the common ancestor (star on the trunk of a small tree);
#    SNV2 in only some -> mutation of a branch (star on one branch). The yellow frame and the private row were dropped.
px, py = PANELS[3]  # step "carrier sets" drawn in slot 4 (user 2026-11-23: swap panels 3 and 4)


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
    s.arrow(cx, py + 144, cx, py + 160, None, "ink2", 3, head=8)
    clone_circles(cx, py + 214, trunk)
    # user 2026-11-24: name where the SNV goes
    s.text(cx, py + 286, "分到 main clone" if trunk else "分到 subclone", "s", "middle", "c4" if trunk else "c2")
s.line(px + 180, py + 18, px + 180, py + 272, "line2", 2.5, dash=True)

# 4  (user 2026-11-23) one clone lacks the SNV. Zoom into it: left = chromosome intact, the SNV simply never
#    happened there -> keep the SNV; right = the whole chromosome piece is gone (copy number loss) -> delete the SNV.
px, py = PANELS[2]  # step "copy-number false absence" drawn in slot 3 (swapped with the carrier-set panel)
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
s.arrow(L[0], Y + R + 3, L[0], Y + R + 14, None, "ink2", 3, head=8)
star(L[0] - 14, py + 248, 14)
check(L[0] + 24, py + 254, 1.1)
s.arrow(Rt[0], Y + R + 2, Rt[0], Y + R + 9, None, "ink2", 3, head=6)
star(Rt[0] - 34, py + 240, 11)
s.arrow(Rt[0] - 20, py + 240, Rt[0] - 12, py + 240, None, "ink2", 2.5, head=6)
trash(Rt[0] + 8, py + 238, 0.42)
# user 2026-11-24: name the two cases
s.text(L[0], py + 286, "沒有這個突變", "s", "middle", "ink")
s.text(Rt[0], py + 286, "發生 LOH", "s", "middle", "mut")

# 5  (user 2026-11-24, option A) continue step 4 with the same 8 clones and the same nested circles, one level more.
#    Rows = SNV1 / SNV2 / SNV3, columns = clone 1..8 as in step 1 (patterns as in step 1's star slots and the real
#    HG008 tree): SNV1 in all 8, SNV2 in clones 2-8, SNV3 in clones 5-8. Each row's carriers sit inside the row above
#    -> nested circles green > purple > pink -> tree: main clone -> subclone -> deeper subclone; clone 1 branches off.
px, py = PANELS[4]
CYAN, PINK = "c5", "c6"
def stars(x, y, cols, r=9, d=19):
    x0 = x - d * (len(cols) - 1) / 2
    for i, c in enumerate(cols):
        star(x0 + i * d, y, r, c=c)


ROWS5 = [("SNV1", "mut", "c1", range(8), "8 株"), ("SNV2", "c3", "c2", range(1, 8), "7 株"),
         ("SNV3", CYAN, PINK, range(4, 8), "4 株")]
CX0, CDX = px + 92, 26
s.text(px + 14, py + 22, "第幾株", "s", "start", "ink2")
for j in range(8):
    s.text(CX0 + j * CDX, py + 22, str(j + 1), "s", "middle", "ink2")
for k, (name, scol, ring, have, n) in enumerate(ROWS5):
    y = py + 46 + k * 30
    s.text(px + 14, y + 6, name, "s", "start", "ink")
    for j in range(8):
        x = CX0 + j * CDX
        if j in have:
            s.circle(x, y, 11, ring, None, op=0.25)
            s.circle(x, y, 11, None, ring, 2)
            star(x, y, 6.5, c=scol)
        else:
            s.circle(x, y, 11, "on", "cellline", 1.5)
    s.text(px + 300, y + 6, n, "s", "start", "ink2")
s.arrow(px + 180, py + 128, px + 180, py + 144, None, "ink2", 3, head=8)
# nested circles: same drawing as step 4, one level more
NX, NY = px + 82, py + 206
s.circle(NX, NY, 52, "c1", None, op=0.22)
s.circle(NX, NY, 52, None, "c1", 3.5)
s.circle(NX + 12, NY + 10, 34, "c2", None, op=0.28)
s.circle(NX + 12, NY + 10, 34, None, "c2", 3)
s.circle(NX + 22, NY + 18, 17, PINK, None, op=0.3)
s.circle(NX + 22, NY + 18, 17, None, PINK, 3)
star(NX - 28, NY - 22, 9)
star(NX + 2, NY - 8, 8, c="c3")
star(NX + 22, NY + 18, 7.5, c=CYAN)
s.arrow(NX + 60, NY, NX + 88, NY, None, "ink2", 3, head=9)
# tree: main clone -> (SNV2) subclone -> (SNV3) deeper subclone (user 2026-11-24: dashed "clone 1" leaf removed)
T1, T2, T3, TY = px + 196, px + 262, px + 328, NY - 8
s.line(T1 + 15, TY, T2 - 13, TY, "line2", 3.5)
s.line(T2 + 13, TY, T3 - 13, TY, "line2", 3.5)
star((T1 + T2) / 2, TY - 14, 8, c="c3")
star((T2 + T3) / 2, TY - 14, 8, c=CYAN)
s.circle(T1, TY, 15, "c1", None, op=0.22)
s.circle(T1, TY, 15, None, "c1", 3)
star(T1, TY, 7)
for x, col, cs in [(T2, "c2", ["mut", "c3"]), (T3, PINK, ["mut", "c3", CYAN])]:
    s.rect(x - 13, TY - 13, 26, 26, col, None, r=4, op=0.2)
    s.rect(x - 13, TY - 13, 26, 26, None, col, r=4, sw=2.5)
    stars(x, TY, cs, r=4.2, d=8)
s.text(px + 180, py + 284, "被上一列包住 → 是它的後代", "b", "middle", "ink")


# pill on the step-3 -> step-4 connector (user 2026-11-24)
s.rect(556, 294, 270, 32, "on", "ink2", r=16, sw=2)
for k in range(3):
    star(580 + k * 22, 310, 9)
s.text(640, 317, "剩下的 SNV 用來建樹", "s", "start", "ink")


def compact(svg):
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:none(?:;stroke-width:[0-9.]+)?"', r'fill="\1"', svg)
    svg = re.sub(r'style="fill:(#[0-9A-Fa-f]{6});stroke:(#[0-9A-Fa-f]{6});stroke-width:([0-9.]+)"',
                 r'fill="\1" stroke="\2" stroke-width="\3"', svg)
    svg = re.sub(r'(\d)\.0(?=["\s,])', r'\1', svg)
    return svg


NOTES = ("這頁只用圖，講 HG008 參考樹怎麼從 8 株單細胞衍生 clone 建出來，照箭頭由左上到右下。"
         "第一格：8 個圓是 8 株 clone，圓裡的紅星是這一株 call 到的 SNV，每株帶的組合不同；左上的星 8 株都有，右上的星除了第一株都有，左下的星只有後四株有，右下的星每株各自不同。中間淡色的星是很弱的 call。"
         "第二格：放大鏡看清楚每顆星，清楚的星留下，淡色的星丟進垃圾桶。下面兩行是門檻：VAF 至少 0.25、QUAL 至少 20 才留下；只要有一株的 VAF 低於 0.25，或帶它的各株 QUAL 中位數低於 20，就丟掉。"
         "第三格：拿一個 SNV 看 8 株，下排第二株沒有這顆星，用虛線圈起來。把這株放大看，有兩種可能。左邊：兩條染色體都完整，只是星的位置是空的，代表這株真的沒有發生這個突變，這個 SNV 保留，打勾。右邊：藍色那條染色體的這一整段都不見了，紅色虛線框起來，代表星本來可能有，但跟著這段染色體一起丟了，分不出來，所以這個 SNV 丟進垃圾桶，不拿來建樹。左邊留下來的 SNV 順著箭頭往下，中間白色標籤寫的就是：剩下的 SNV 才拿來建樹。"
         "第四格：前面兩格把不可靠的 SNV 去掉後，一次拿一個 SNV，看 8 株中哪幾株有。左邊是 SNV1，8 株全都有，所以它是共同祖先就有的突變，畫在大的綠色圓圈裡，也就是 main clone。右邊是 SNV2，只有下排 4 株有，所以它是某幾株才有的突變，畫在綠色圓圈裡面那個紫色的小圓圈，也就是 subclone。"
         "第五格接著第四格，用同樣的 8 株、同樣的圓圈畫法，多往下一層。最上面一排數字是第 1 到第 8 株，和第一格同樣的順序。下面三列各是一個 SNV，塗色的格子代表這一株有它：SNV1 8 株都有；SNV2 第 2 到第 8 株有，7 株；SNV3 第 5 到第 8 株有，4 株。上下對齊看：SNV3 塗色的格子全部落在 SNV2 塗色的範圍裡，SNV2 又全部落在 SNV1 裡，一列被上一列包住。被包住就代表它比較晚發生，是上一層的後代。所以左下畫成第四格那種圓圈，再多一層：綠圈是 main clone，裡面紫圈是帶 SNV2 的 subclone，再裡面粉圈是帶 SNV3 的更下層 subclone。右邊把圓圈轉成樹：綠色 main clone，往右的枝上多了金黃色的 SNV2，接到紫色方框；再往右多了藍綠色的 SNV3，接到粉紅方框。8 株真實資料也是同樣的做法，一列一列看誰被誰包住，就排出整棵樹；如果兩列只有部分重疊，就排不進同一棵樹。"
         "註：程式實際是先依幾株共有分類，再排除拷貝數假缺失；這裡把兩格對調，先做完兩次過濾再建集合。對調後建樹用的 SNV 相同，樹也相同，只有 private 的數量會變（private 不拿來建樹）。"
         "這是示意圖，星星數是簡化過的，真實數字在前面的報告裡。")

n = ORDER.index("hg008-build") + 1
html = f"""<section id="hg008-build" style="background:#FBFBF8; color:#1F2A37; font-family:'Noto Sans TC', Arial, sans-serif; display:flex; flex-direction:column; justify-content:center; padding:64px 128px 150px">
{compact(svg_markup(s, "HG008 參考樹的建樹步驟：8 株 clone 的 SNV → 丟掉弱 call → 依幾株共有分類 → 排除染色體丟失造成的缺失 → 依包住或分開的規則排成樹"))}
<div style="position:absolute; left:128px; right:128px; bottom:64px; display:flex; flex-direction:row; justify-content:space-between">
<p style="font-size:24px; color:#5A6A62">{escape(DECK_TITLE)}</p>
<p style="font-size:24px; color:#5A6A62">{n} / {len(ORDER)}</p>
</div>
<aside>{escape(NOTES)}</aside>
</section>
"""
write_page("hg008-build", html)
