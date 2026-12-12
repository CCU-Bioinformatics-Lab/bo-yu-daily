"""Page 8 (gain-timing): does the SNV happen before or after the HP1 gain, and how often.

BRIEF.md P8. Pure picture. Top: two sequences of the same cell (page 4 style: white circle with green outline,
HP1 bar blue, HP2 bar orange, HP1 SNV = red star, gain = one extra HP1 copy, red lightning bolt = an event happens).
  row A: cell -> SNV -> gain -> both HP1 copies carry the star (2 copies)
  row B: cell -> gain -> SNV -> only one HP1 copy carries the star (1 copy)
Bottom (F-4, baseline left): CONIPHER = dice + a bar split fixed at 1/2 | 1/2 between outcome A and B;
diplosim = dice + the same bar with a slider at q (scale 0-1, real ONT cell lines 0.1-0.9 shaded).
New icon (to propose in BRIEF.md): split bar with a slider knob = an adjustable proportion.
"""
from slidekit import S, page, write_page

W, H = 1200, 640
s = S("gain-timing", W, H)

BW, BH = 76, 14


def bolt(x, y, sc=1.0):
    """Red lightning bolt (page 5): an event happens here."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], "mut", "on", 1.5)


def cell(x, y, r, bars, bw=BW, bh=BH, gap=22, sr=10, sw=4):
    """bars: list of (hp, has_star). HP1 SNV = red star."""
    s.circle(x, y, r, "on", "c1", sw)
    n = len(bars)
    for i, (hp, st) in enumerate(bars):
        by = y + (i - (n - 1) / 2) * gap
        s.bar(x - bw / 2, by, bw, hp, bh)
        if st:
            s.star(x - bw * .12, by, sr, "mut")


# ---- top: the two orders --------------------------------------------------------------------------------
R = 60
XS = [230, 560, 890]
ROWS = {
    "A": (95, [[("hp1", 0), ("hp2", 0)], [("hp1", 1), ("hp2", 0)], [("hp1", 1), ("hp1", 1), ("hp2", 0)]], ["SNV", "gain"]),
    "B": (265, [[("hp1", 0), ("hp2", 0)], [("hp1", 0), ("hp1", 0), ("hp2", 0)], [("hp1", 1), ("hp1", 0), ("hp2", 0)]], ["gain", "SNV"]),
}
for key, (y, cells, events) in ROWS.items():
    for x, bars in zip(XS, cells):
        cell(x, y, R, bars)
    for i, ev in enumerate(events):
        x0, x1 = XS[i] + R + 10, XS[i + 1] - R - 10
        s.arrow(x0, y, x1, y, None, "ink2", 3, head=11)
        mx = (x0 + x1) / 2
        bolt(mx, y - 34, 1.15)
        s.text(mx, y + 38, ev, "big", "middle", "ink")
    # the outcome: a soft highlight ring around the result cell
    s.circle(XS[2], y, R + 10, None, "line2", 2, dash=True)
# HP1 / HP2 legend once, on the first cell of row A
s.text(XS[0] - R - 14, 95 - 11 + 7, "HP1", "b", "end", "hp1")
s.text(XS[0] - R - 14, 95 + 11 + 7, "HP2", "b", "end", "hp2")
# star count of the outcome, as stars beside the result
for key, n in (("A", 2), ("B", 1)):
    y = ROWS[key][0]
    for j in range(n):
        s.star(XS[2] + R + 40 + j * 34, y, 14, "mut")

s.line(30, 360, W - 30, 360, "line", 2)

# ---- bottom: how often each order happens -------------------------------------------------------------------
PY = 380
PW, PHt = 560, 248
PANELS = [(20, "CONIPHER", .5), (620, "diplosim", .7)]


def dice(x, y, sz=56):
    s.rect(x, y, sz, sz, "on", "hp1", r=11, sw=3)
    for px, py in ((.27, .27), (.73, .27), (.5, .5), (.27, .73), (.73, .73)):
        s.circle(x + sz * px, y + sz * py, sz * .08, "hp1", None)


def mini(x, y, two):
    cell(x, y, 36, [("hp1", 1), ("hp1", 1 if two else 0), ("hp2", 0)], bw=46, bh=9, gap=14, sr=8, sw=3)


for px, name, split in PANELS:
    s.rect(px, PY, PW, PHt, "panel", None, r=14)
    s.text(px + PW / 2, PY + 40, name, "big", "middle", "ink")
    dice(px + 24, PY + 128)
    bx, bw, by, bh = px + 104, 420, PY + 138, 40
    sx = bx + bw * split
    s.rect(bx, by, sx - bx, bh, "hp1l", None, r=6)
    s.rect(sx, by, bx + bw - sx, bh, "panel2", None, r=6)
    s.rect(bx, by, bw, bh, None, "ink2", r=6, sw=2)
    # which outcome each part stands for (mini result cells above)
    mini((bx + sx) / 2, by - 46, True)
    mini((sx + bx + bw) / 2, by - 46, False)
    if name == "CONIPHER":
        s.line(sx, by - 6, sx, by + bh + 6, "ink", 4)
        s.text((bx + sx) / 2, by + 30, "1\u20442", "big", "middle", "ink")
        s.text((sx + bx + bw) / 2, by + 30, "1\u20442", "big", "middle", "ink")
    else:
        # scale 0..1 under the bar, real range 0.1-0.9 shaded
        ty = by + bh + 22
        r0, r1 = bx + bw * .1, bx + bw * .9
        s.rect(r0, ty - 6, r1 - r0, 12, "hp1l", None, r=6)
        s.line(bx, ty, bx + bw, ty, "ink2", 2)
        for t in (0, .1, .9, 1):
            s.line(bx + bw * t, ty - 8, bx + bw * t, ty + 8, "ink2", 2)
        s.text((r0 + r1) / 2, ty + 34, "0.1–0.9", "b", "middle", "ink")
        # slider knob at q, with a two-way arrow (adjustable)
        s.line(sx, by - 6, sx, by + bh + 6, "ink", 4)
        s.circle(sx, by + bh / 2, 14, "on", "ink", 4)
        s.text((bx + sx) / 2, by + 30, "q", "big", "middle", "ink")
        s.arrow(sx - 8, by + bh + 4, sx - 46, by + bh + 4, None, "mut", 3, head=9)
        s.arrow(sx + 8, by + bh + 4, sx + 46, by + bh + 4, None, "mut", 3, head=9)

TITLE = "SNV 在 gain 之前或之後：CONIPHER 固定一半，diplosim 比例 q 可調"
NOTES = ("上面兩列是同一顆細胞的兩種先後順序，藍色是 HP1、橘色是 HP2，紅星是 HP1 上的 SNV，閃電表示事件發生。"
         "第一列先發生 SNV，再發生 gain：多複製出來的那條 HP1 也帶著紅星，所以兩條 HP1 都有星，最後是兩顆星。"
         "第二列先 gain，之後才發生 SNV：SNV 只落在其中一條 HP1 上，最後只有一顆星。"
         "下面比較兩個模擬器怎麼決定走哪一種。左邊 CONIPHER 像擲骰子，兩種順序固定各一半，長條從中間切開，兩邊都是二分之一。"
         "右邊 diplosim 的切點是一個可以左右滑動的比例 q，q 是 SNV 先於 gain 的比例；下面的刻度是零到一，淺藍的範圍是真實 ONT 細胞株看到的大約 0.1 到 0.9。")

write_page("gain-timing", page("gain-timing", TITLE, s, notes=NOTES))
