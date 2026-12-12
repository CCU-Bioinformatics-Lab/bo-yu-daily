"""Page 4 (body-events): cancer cells in a body, one cell magnified, and four copy-number events.

BRIEF.md P4. Pure picture, no sentences. Left: a person (S.person) with a magnifier over the torso; the lens shows
green cancer cells among grey normal cells. Middle: one cancer cell drawn large, holding an HP1 bar (blue) and an
HP2 bar (orange) with a red SNV star on each. Right: four panels, the same cell after each event:
LOH (HP2 replaced by a copy of HP1), gain (one extra HP1), loss (a piece of HP2 cut out, red dashed box per
ICONS.md), WGD (every bar doubled). Stars stay on the copies they belong to.
New icons (person with tumour, LOH / gain / loss / WGD bar drawings) are described in the page report for approval.
"""
import math

from slidekit import S, page, write_page

W, H = 1200, 620
s = S("body-events", W, H)

# ---- person with a magnifier over the tumour -------------------------------------------------------------
PX, PY, PH = 150, 30, 560
s.person(PX, PY, PH, "panel2", "line2")
LX, LY, LR = 165, 350, 66          # lens
# white lens with the tumour inside: green cancer cells among grey normal cells
s.circle(LX, LY, LR, "on", None)


def tumour(dx, dy):
    return "c1" if (dx * dx + dy * dy) < .42 else "normal"


s.cluster(LX, LY, LR - 12, LR - 12, tumour, r=10)
s.circle(LX, LY, LR, None, "ink2", 7)
s.line(LX + LR * .72, LY + LR * .72, LX + LR * 1.55, LY + LR * 1.55, "ink2", 12)
PICK = (LX + 16, LY - 54 + 3 * 10 * 2 * .88)  # a green cell in the cluster grid (row 3), magnified next
s.circle(PICK[0], PICK[1], 13, None, "mut", 3)

# ---- the magnified cell ------------------------------------------------------------------------------------
CX, CY, CR = 545, 315, 150
# zoom lines from the picked cell to the big cell
for sgn in (-1, 1):
    s.line(PICK[0], PICK[1] + sgn * 13, CX - 40, CY + sgn * (CR - 6), "line2", 2, dash=True)
s.circle(CX, CY, CR, "on", "c1", 6)
s.text(CX, CY + CR + 40, "細胞", "big", "middle", "ink")  # user comment 2026-12-12
BX0, BW_, BH_ = 478, 182, 26
Y1, Y2 = CY - 40, CY + 40
s.bar(BX0, Y1, BW_, "hp1", BH_)
s.bar(BX0, Y2, BW_, "hp2", BH_)
s.text(BX0 - 12, Y1 + 8, "HP1", "b", "end", "hp1")
s.text(BX0 - 12, Y2 + 8, "HP2", "b", "end", "hp2")
SX1, SX2 = BX0 + 66, BX0 + 136    # star positions along the bar
s.star(SX1, Y1, 17, "mut")
s.star(SX2, Y2, 17, "c5")  # user comment 2026-12-12: HP2 SNV not red, bright (cyan)

# ---- four event panels ----------------------------------------------------------------------------------------
PNX, PNW, PNH = 790, 400, 140
RW, RH, RR = 96, 13, 64           # small bar width / height, small cell radius
ROWS = [CY - 225, CY - 75, CY + 75, CY + 225]
f1, f2 = (SX1 - BX0) / BW_, (SX2 - BX0) / BW_


def small_bar(x, y, col, star_at, cut=False):
    x0 = x - RW / 2
    if col == "gone":  # whole HP2 gone (user 2026-12-12): empty red dashed box where the bar was, no star
        s.rect(x0, y - RH / 2 - 4, RW, RH + 8, None, "mut", r=3, dash=True, sw=2.5)
        return
    if cut:  # ICONS: missing piece = bar broken, gap in a red dashed box
        g0, g1 = x0 + RW * .12, x0 + RW * .50
        s.bar(x0, y, g0 - x0, col, RH)
        s.bar(g1, y, x0 + RW - g1, col, RH)
        s.rect(g0 + 1, y - RH / 2 - 5, g1 - g0 - 2, RH + 10, None, "mut", r=3, dash=True, sw=2.5)
    else:
        s.bar(x0, y, RW, col, RH)
    s.star(x0 + RW * star_at, y, 9.5, "c5" if col == "hp2" else "mut")  # HP2 SNV bright cyan (user 2026-12-12)


EVENTS = [
    # user 2026-12-12: LOH = HP2 simply disappears; the old "loss" panel becomes copy-neutral LOH (HP2 gone, HP1 doubled)
    ("LOH", [("hp1", f1), ("gone", f2)]),
    ("gain", [("hp1", f1), ("hp1", f1), ("hp2", f2)]),
    ("copy-neutral LOH", [("hp1", f1), ("hp1", f1)]),
    ("WGD", [("hp1", f1), ("hp1", f1), ("hp2", f2), ("hp2", f2)]),
]
for (name, bars), ry in zip(EVENTS, ROWS):
    s.rect(PNX, ry - PNH / 2, PNW, PNH, "panel", None, r=14)
    if name == "copy-neutral LOH":  # too long for one line beside the cell
        s.text(PNX + 30, ry - 6, "copy-neutral", "h", "start", "ink")
        s.text(PNX + 30, ry + 30, "LOH", "big", "start", "ink")
    else:
        s.text(PNX + 30, ry + 11, name, "big", "start", "ink")
    cx = PNX + PNW - 30 - RR - 40
    s.circle(cx, ry, RR, "on", "c1", 3.5)
    n = len(bars)
    gap = 26 if n <= 2 else (22 if n == 3 else 18)
    for i, (col, at) in enumerate(bars):
        y = ry + (i - (n - 1) / 2) * gap
        small_bar(cx, y, "gone" if col == "gone" else ("hp2" if col.startswith("hp2") else "hp1"), at, cut=col.endswith("cut"))
    # arrow from the big cell's edge to the panel
    ang = math.atan2(ry - CY, PNX - CX)
    sx, sy = CX + (CR + 8) * math.cos(ang), CY + (CR + 8) * math.sin(ang)
    s.arrow(sx, sy, PNX - 8, ry, None, "ink2", 3, head=11)

TITLE = "癌細胞裡的事件：LOH、gain、copy-neutral LOH、WGD"
NOTES = ("這是一個人，身體裡有一團細胞已經癌化。放大鏡裡綠色的是癌細胞，灰色的是正常細胞。"
         "我們挑一顆癌細胞放大：裡面有兩條染色體，藍色是 HP1、橘色是 HP2，星星是 SNV，HP1 上的是紅星、HP2 上的是青色星，各有一個。"
         "這顆細胞之後可能發生四種事件。第一種 LOH：橘色那條直接不見了，紅色虛線框是它原本的位置，上面的青色星也跟著消失，只剩藍色一條。"
         "第二種 gain：藍色那條多複製一條，新的那條也帶紅星。"
         "第三種 copy-neutral LOH：橘色那條不見了，但藍色那條多複製一條，所以條數不變，兩條都是藍的，紅星也跟著複製。"
         "第四種 WGD：整組染色體一起加倍，變成兩條藍、兩條橘，紅星和青色星也跟著複製。")

write_page("body-events", page("body-events", TITLE, s, notes=NOTES))
