"""Page 7 (second-event): why a second event at the same position matters, CONIPHER (left) vs diplosim (right).

BRIEF.md "第 7 頁重做". Pure picture, three rows, CONIPHER left | black divider (user 2026-12-12) | diplosim right.
Row 1, reachable copy states: a 1+1 cell and one event reach only 2+1, 1+2, 2+2, 1+0, 2+0 (CONIPHER tx_simulation,
one copy-number event per position). diplosim reaches the same five plus 3+0 (2+0 -> gain -> 3+0), highlighted, with
the real number: HCC1395 31% of the genome is in states one event cannot make (ASCAT 5 kHz, total copies, not HP).
Row 2, SNV copy number: in a 2+0 segment the SNV sits on 1 or 2 HP1 copies; in a 3+0 segment on 1, 2 or 3.
Row 3, copies lost after WGD (unchanged): CONIPHER 1+1 -> WGD -> 2+2; diplosim 1+1 -> WGD -> 2+2 -> loss -> 2+1.
Visual language of pages 4/5: white cell with green outline, HP1 blue / HP2 orange bars, HP1 SNV red star, HP2 SNV
cyan star, whole lost bar = empty red dashed box, red bolt = an event happens.
"""
from slidekit import S, page, tag, write_page

W, H = 1200, 660
s = S("second-event", W, H)
SX = {"hp1": -12, "hp2": 16}          # star x offset on each haplotype's bar (full-size cells)
STAR = {"hp1": "mut", "hp2": "c5"}

LP = (10, 475)      # CONIPHER panel x range
RP = (495, 1190)    # diplosim panel x range
ROWS = [(156, 200), (350, 165), (527, 165)]   # (centre y, panel height)


def bolt(x, y, fill="mut", sc=1.25):
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], fill, "on", 1.5)


def cell(x, y, bars, r=50, bw=74, bh=11, stars=None, sw=3.5):
    """A cell with bars. bars: 'hp1' / 'hp2' / 'gone'. stars: indices of bars carrying a star
    (default: every bar; [] = none)."""
    s.circle(x, y, r, "on", "c1", sw)
    n = len(bars)
    gap = {1: 0, 2: bh * 2.2, 3: bh * 1.9, 4: bh * 1.55}[n]
    for i, b in enumerate(bars):
        by = y + (i - (n - 1) / 2) * gap
        if b == "gone":
            s.rect(x - bw / 2, by - bh / 2 - 2, bw, bh + 4, None, "mut", r=2, dash=True, sw=2 if r > 35 else 1.6)
            continue
        s.bar(x - bw / 2, by, bw, b, bh)
        if stars is None or i in stars:
            s.star(x + SX[b] * bw / 74, by, bh * 0.85, STAR[b])


def step(x1, x2, y, label, r1=50, r2=50, sc=1.25, above=True):
    """Arrow from the cell at x1 to the cell at x2 with a bolt in the middle; label above (or below)."""
    s.arrow(x1 + r1 + 6, y, x2 - r2 - 6, y, None, "line2", 4, head=12)
    mx = (x1 + x2) / 2
    bolt(mx, y, "mut", sc)
    if label:
        if above:
            s.text(mx, y - 25 * sc - 10, label, "big", "middle", "mut")
        else:
            s.text(mx, y + 20 * sc + 26, label, "b", "middle", "mut")


# panels, column headers, black divider (user comment 2026-12-12)
for ry, ph in ROWS:
    s.rect(LP[0], ry - ph / 2, LP[1] - LP[0], ph, "panel", r=14)
    s.rect(RP[0], ry - ph / 2, RP[1] - RP[0], ph, "panel", r=14)
s.text(sum(LP) / 2, 38, "CONIPHER", "big", "middle", "ink")
s.text(sum(RP) / 2, 38, "diplosim", "big", "middle", "ink")
MX = (LP[1] + RP[0]) / 2
s.line(MX, 10, MX, ROWS[-1][0] + ROWS[-1][1] / 2 + 4, "ink", 4)

START = ["hp1", "hp2"]

# ---- Row 1: states one event can reach ---------------------------------------------------------------
y = ROWS[0][0]
RS, BWS, BHS = 28, 36, 7          # small result cells
ONE = [("2+1", ["hp1", "hp1", "hp2"]), ("1+2", ["hp1", "hp2", "hp2"]), ("2+2", ["hp1", "hp1", "hp2", "hp2"]),
       ("1+0", ["hp1", "gone"]), ("2+0", ["hp1", "hp1", "gone"])]
TOP, BOT = y - 54, y + 38


def five(x0, sx, gap=88):
    """1+1 start cell at sx -> one event -> five small result cells (3 on top, 2 below) from x0.
    Returns the centre of the 2+0 cell."""
    cell(sx, y, START, r=42, bw=62, bh=10, stars=[])
    s.arrow(sx + 48, y, x0 - RS - 8, y, None, "line2", 4, head=12)
    bolt((sx + 48 + x0 - RS - 8) / 2, y, "mut", 1.0)
    pos = [(x0, TOP), (x0 + gap, TOP), (x0 + 2 * gap, TOP), (x0, BOT), (x0 + gap, BOT)]
    for (lab, bars), (cx, cy) in zip(ONE, pos):
        cell(cx, cy, bars, r=RS, bw=BWS, bh=BHS, stars=[], sw=2.5)
        s.text(cx, cy + RS + 21, lab, "n", "middle", "ink2")
    return pos[-1]


five(208, 62)
x20, y20 = five(688, 552)
# diplosim only: 2+0 -> gain -> 3+0, highlighted, with the real HCC1395 number
X30, R30 = 975, 34
s.circle(X30, y20, R30 + 12, "hl", None)
step(x20, X30, y20, None, r1=RS, r2=R30 + 4, sc=0.9)
s.text((x20 + X30) / 2 + 10, y20 + 44, "gain", "b", "middle", "mut")
cell(X30, y20, ["hp1", "hp1", "hp1", "gone"], r=R30, bw=40, bh=8, stars=[], sw=3)
s.text(X30, y20 - R30 - 20, "3+0", "b", "middle", "mut")
tag(s, 1040, y20 - 18, "實際結果", "real")
s.text(1040, y20 + 22, "HCC1395 31%", "b", "start", "c4")

# ---- Row 2: how many copies carry the SNV -------------------------------------------------------------
y = ROWS[1][0]
R2 = 46
for i, cx in enumerate([150, 330]):          # CONIPHER: 2+0, SNV on 1 or 2 copies
    cell(cx, y - 8, ["hp1", "hp1", "gone"], r=R2, bw=66, bh=11, stars=list(range(i + 1)))
    s.text(cx, y - 8 + R2 + 26, str(i + 1), "b", "middle", "mut")
for i, cx in enumerate([640, 840, 1040]):    # diplosim: 3+0, SNV on 1, 2 or 3 copies
    cell(cx, y - 8, ["hp1", "hp1", "hp1", "gone"], r=R2, bw=58, bh=10, stars=list(range(i + 1)))
    s.text(cx, y - 8 + R2 + 26, str(i + 1), "b", "middle", "mut")

# ---- Row 3: copies lost after WGD (unchanged content) -----------------------------------------------
y = ROWS[2][0] + 8
cx = [110, 370]
cell(cx[0], y, START)
step(cx[0], cx[1], y, "WGD")
cell(cx[1], y, ["hp1", "hp1", "hp2", "hp2"])

dx = [570, 835, 1108]
cell(dx[0], y, START)
step(dx[0], dx[1], y, "WGD")
cell(dx[1], y, ["hp1", "hp1", "hp2", "hp2"])
step(dx[1], dx[2], y, "loss")  # user 2026-12-12: label the post-WGD loss step
cell(dx[2], y, ["hp1", "hp1", "hp2", "gone"])

# legend (once)
LX = 420
s.bar(LX, 640, 56, "hp1", 12)
s.text(LX + 66, 648, "HP1", "b", "start", "hp1")
s.bar(LX + 170, 640, 56, "hp2", 12)
s.text(LX + 236, 648, "HP2", "b", "start", "hp2")

TITLE = "一次事件做不出的拷貝狀態、SNV 份數、WGD 之後再丟：CONIPHER vs diplosim"
NOTES = ("左邊 CONIPHER，右邊 diplosim。定序只看到最後有幾條。"
         "第一列：1+1 的細胞發生一次事件，只會變成 2+1、1+2、2+2、1+0、2+0 這五種，CONIPHER 就停在這裡；"
         "diplosim 還能從 2+0 再 gain 成 3+0。HCC1395 實際有 31% 的基因組在一次事件做不出來的狀態，"
         "這是 ASCAT 的條數，不分 HP，可能含 WGD。"
         "第二列：2+0 裡 SNV 只會在 1 條或 2 條上；3+0 裡可以在 1、2、3 條上，份數記錄了事件的先後。"
         "第三列：WGD 之後 CONIPHER 停在 2+2，diplosim 再 loss 一條變成 2+1。")

write_page("second-event", page("second-event", TITLE, s, notes=NOTES))
