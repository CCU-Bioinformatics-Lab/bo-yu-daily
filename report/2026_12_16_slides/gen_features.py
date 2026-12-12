"""Page 3 (features): overview of the five long-read features diplosim adds over CONIPHER (BRIEF 特徵總覽頁).

One row of five boxes ①–⑤ (same numbers and colour #2C5F9E as the slidekit BADGE on each feature page), each a
small icon taken from its page plus a short label. Between ② and ③ a smaller grey box 拷貝數事件 = the background
pages (body-events, event-trees), not a new feature: grey, smaller, no number. Pure picture apart from the title.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 450
s = S("features", W, H)

GAP = 12
WIDE, NARROW, GREY = 336, 168, 120  # user 2026-12-12: grey box removed, then put back
# (kind, width): kind = feature number or "grey"
ROW = [(1, NARROW), (2, NARROW), ("grey", GREY), (3, WIDE), (4, NARROW), (5, NARROW)]
LABEL = {1: "HP 分相", 2: "讀數配對", 3: "第二次事件", 4: "突變消失", 5: "多拷貝配對"}
Y0, Y1 = 8, H - 8
IY = 222          # icon centre line
LY = 392          # label baseline


def starpts(x, y, r):
    return [(x + (r if i % 2 == 0 else r * .45) * math.cos(-math.pi / 2 + i * math.pi / 5),
             y + 1 + (r if i % 2 == 0 else r * .45) * math.sin(-math.pi / 2 + i * math.pi / 5)) for i in range(10)]


def ostar(x, y, r, fill="mut"):
    """Star with a white outline so it stays visible on a coloured HP bar (pages 4, 9)."""
    s.poly(starpts(x, y, r), fill, "on", 2)


def gone_star(x, y, r):
    """Lost SNV: faint dashed outline star where it was (page 9)."""
    d = " ".join(f"{a:.1f},{b:.1f}" for a, b in starpts(x, y, r))
    s.raw(f'<polygon points="{d}" fill="none" stroke="#D23A2E" stroke-width="2.4" stroke-dasharray="4 3" opacity="0.8"/>')


def bolt(x, y, sc=1.0, col="mut"):
    """Lightning bolt (pages 5, 8): a copy-number event happens here."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], col, "on", 1.5)


def site(x, y, on, r):
    """Read-pair glyph dot: solid red = alt, hollow red circle = ref (page 8)."""
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2.5)


def glyph(x, y, p, r=6, gap=20):
    s.line(x - 10, y, x + gap + 10, y, "ink", 2.5)
    site(x, y, p[0] == "1", r)
    site(x + gap, y, p[1] == "1", r)


def number(cx, k):
    """Circled number, same as the corner badge on the feature page."""
    s.circle(cx, 50, 25, "on", "hp1", 3.5)
    s.text(cx, 61, str(k), "big", "middle", "hp1")


def cell(x, y, r):
    s.circle(x, y, r, "on", "c1", 4 if r > 40 else 3)


# ---- icons ----------------------------------------------------------------------------------------------------
def icon_hp(x0, w):
    cx = x0 + 62
    cell(cx, IY, 56)
    s.bar(cx - 40, IY - 16, 80, "hp1", 13)
    s.bar(cx - 40, IY + 18, 80, "hp2", 13)
    ostar(cx - 14, IY - 16, 14, "mut")
    ostar(cx + 16, IY + 18, 14, "c5")
    s.text(cx + 60, IY - 9, "HP1", "b", "start", "hp1")
    s.text(cx + 60, IY + 25, "HP2", "b", "start", "hp2")


def icon_pair(x0, w):
    cx = x0 + w / 2
    y = IY - 30
    s.line(cx - 66, y, cx + 66, y, "ink", 4)
    site(cx - 30, y, True, 11)
    site(cx + 30, y, False, 11)
    # legend alt / ref (ICONS.md)
    lx = cx - 30
    site(lx, IY + 30, True, 8); s.text(lx + 18, IY + 37, "alt", "b", "start", "ink")
    site(lx, IY + 66, False, 8); s.text(lx + 18, IY + 73, "ref", "b", "start", "ink")


def mini_cell(x, y, kind):
    """Small cell for the LOH -> gain strip: 'start' = HP1+HP2, 'loh' = HP1 + empty box, 'gain' = 2xHP1 + empty box."""
    r, bw, bh = 34, 46, 9
    cell(x, y, r)
    if kind == "start":
        s.bar(x - bw / 2, y - 9, bw, "hp1", bh); ostar(x - 8, y - 9, 9, "mut")
        s.bar(x - bw / 2, y + 10, bw, "hp2", bh); ostar(x + 9, y + 10, 9, "c5")
    elif kind == "loh":
        s.bar(x - bw / 2, y - 9, bw, "hp1", bh); ostar(x - 8, y - 9, 9, "mut")
        s.rect(x - bw / 2, y + 3, bw, 14, None, "mut", r=2, dash=True, sw=2)
    else:
        s.bar(x - bw / 2, y - 17, bw, "hp1", bh); ostar(x - 8, y - 17, 9, "mut")
        s.bar(x - bw / 2, y - 2, bw, "hp1", bh); ostar(x - 8, y - 2, 9, "mut")
        s.rect(x - bw / 2, y + 8, bw, 14, None, "mut", r=2, dash=True, sw=2)


def icon_second(x0, w):
    xs = [x0 + 44, x0 + w / 2, x0 + w - 44]
    for a, b, name in ((xs[0], xs[1], "LOH"), (xs[1], xs[2], "gain")):
        s.arrow(a + 37, IY, b - 37, IY, None, "line2", 3, head=8)
        mx = (a + b) / 2
        bolt(mx, IY, 1.0)
        s.text(mx, IY - 34, name, "b", "middle", "mut")
    for x, k in zip(xs, ("start", "loh", "gain")):
        mini_cell(x, IY, k)


def icon_loss(x0, w):
    cx = x0 + w / 2
    cell(cx, IY, 56)
    s.rect(cx - 40, IY - 30, 80, 26, None, "mut", r=3, dash=True, sw=2.5)
    gone_star(cx, IY - 17, 18)
    s.bar(cx - 40, IY + 18, 80, "hp2", 13)


def icon_multi(x0, w):
    cx = x0 + 56
    cell(cx, IY, 48)
    ys = [IY - 20, IY + 2]
    for y in ys:
        s.bar(cx - 32, y, 64, "hp1", 11)
    ostar(cx - 12, ys[0], 10, "mut"); ostar(cx + 14, ys[0], 10, "mut")
    ostar(cx - 12, ys[1], 10, "mut")
    s.bar(cx - 32, IY + 26, 64, "hp2", 11)
    gx = x0 + 122
    for y, ry, p in ((ys[0], IY - 46, "11"), (ys[1], IY + 30, "10")):
        s.arrow(cx + 34, y, gx - 14, ry, None, "line2", 2.5, head=7)
        glyph(gx, ry, p, r=5, gap=18)


ICON = {1: icon_hp, 2: icon_pair, 3: icon_second, 4: icon_loss, 5: icon_multi}

# ---- row ------------------------------------------------------------------------------------------------------
x = 0
for kind, w in ROW:
    if kind == "grey":
        gy0, gy1 = 110, 340
        s.rect(x, gy0, w, gy1 - gy0, "on", "line2", r=12, sw=2, dash=True)
        bolt(x + w / 2, 175, 1.3, "unphased")
        s.text(x + w / 2, 262, "拷貝數", "h", "middle", "mute")
        s.text(x + w / 2, 292, "事件", "h", "middle", "mute")
    else:
        s.rect(x, Y0, w, Y1 - Y0, "panel", r=14)
        number(x + w / 2, kind)
        ICON[kind](x, w)
        s.text(x + w / 2, LY, LABEL[kind], "big", "middle", "ink")
    x += w + GAP

TITLE = "模擬器特徵"
NOTES = ("這頁是總覽：diplosim 比 CONIPHER 多做的五個 long read 特徵，後面每頁右上角的圓圈編號就對應這裡。"
         "第一，HP 分相，每個 SNV 落在 HP1 或 HP2 上。"
         "第二，讀數配對，一條 read 同時蓋到兩個 SNV，看它們是不是一起出現。"
         "第三，第二次事件，同一個位置先 LOH 再 gain。"
         "第四，突變消失，帶著 SNV 的那條 HP 丟了，SNV 跟著不見。"
         "第五，多拷貝配對，一條 HP 有兩份，每份各自產生 read。"
         "中間灰色的拷貝數事件不是新特徵，是背景，後面兩頁先講癌細胞裡有哪些拷貝數事件、怎麼放進演化樹。")

write_page("features", page("features", TITLE, s, notes=NOTES))
