"""Page 4 (body-events): cancer cells in a body, one cell magnified, and four copy-number events.

BRIEF.md P4. Pure picture, no sentences. Left: a person (S.person) with a magnifier over the torso; the lens shows
green cancer cells among grey normal cells. Middle: one cancer cell drawn large, holding an HP1 bar (blue) and an
HP2 bar (orange) with a red SNV star on each. Right: four panels, the same cell after each event:
LOH (HP2 replaced by a copy of HP1), gain (one extra HP1), loss (a piece of HP2 cut out, red dashed box per
ICONS.md), WGD (every bar doubled). Stars stay on the copies they belong to.
New icons (person with tumour, LOH / gain / loss / WGD bar drawings) are described in the page report for approval.
"""
import math

from slidekit import S, page, write_page, icons

W, H = 1200, 620
s = S("body-events", W, H)

# ---- person with a magnifier over the tumour -------------------------------------------------------------
PICK = icons.tumour_body(s, 150, 30, 560)      # a green cell in the lens, magnified next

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


EVENTS = [
    # user 2026-12-12: LOH = HP2 simply disappears; the old "loss" panel becomes copy-neutral LOH (HP2 gone, HP1 doubled)
    ("LOH", [("hp1", f1), ("gone", None)]),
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
    n = len(bars)
    gap = 26 if n <= 2 else (22 if n == 3 else 18)
    cell = [(hp, [] if at is None else [(RW * (at - .5), 9.5, "c5" if hp == "hp2" else "mut")]) for hp, at in bars]  # HP2 SNV cyan (user 2026-12-12)
    icons.hp_cell(s, cx, ry, RR, cell, RW, RH, gap, pad=4, r_gone=3, sw_gone=2.5)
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
