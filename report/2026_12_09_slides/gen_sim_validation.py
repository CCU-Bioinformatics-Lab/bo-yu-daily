"""12-09 deck page 9 (sim-validation): earlier bulk simulators check reconstruction, not realism.

Sketch agreed by the user 2026-12-07 (BRIEF.md last section); the three simulator-group icons were dropped on request.
Facts: research/literature/surveys/sim_tree_bulk_validation_2026-12-07/summary.md
  - CONIPHER takes parameters from TRACERx421; PhylogicSim500, SimClone1000 from PCAWG (conclusion 2).
  - CONIPHER: no comparison of simulated output with real TRACERx data in paper, supplement, eval/ (conclusion 1).
  - 14 other sources (subagent B): none compares simulated tree distributions with real tumours (conclusion 2).
User 2026-12-07 「幫我畫的更像真實論文會介紹的架構圖」: redrawn in the page-6 (gen_sub_wgs.py) visual language:
  stage header row with color bars, tool chips (left color bar, no thick frame), file icons, thin arrows,
  an evaluation box, and a real-tumour band whose items sit right under the simulated output they were never compared with.
This page is a literature/code summary, so the pill says 文獻整理 (not 示意, not 實際結果).
User 2026-12-07 「真實病人資料和bulk定序資料，也太沒血沒料了八，還有不用加上上面流水線的階段」: stage header row removed;
  patient input = TRACERx summary table (columns from A_conipher.md §5: SNV 數, truncal 比例, purity, coverage, sample 數;
  values illustrative, 示意 pill); simulated and real bulk = ICONS reads (filled red = carries SNV, hollow = not) + alt/depth line.
  PCAWG dropped from the label: it feeds PhylogicSim/SimClone, not CONIPHER (summary.md conclusion 2).
Icons (ICONS.md): file, flow arrows, tree nodes, check/cross with text.
User 2026-12-07 「重新打掉設計，太糟糕了，病人資料不用細到要把資料給顯示出來，還有模擬和真實樹，bulk定序都太擠」:
  rebuilt as a 2x2 grid (columns = 演化樹 / bulk 定序, rows = simulated / real tumour band), one big icon + short label per cell;
  patient = a clump of cells only (no table, no numbers); reconstruction on the right with a green arc back over the top row;
  3 reads per bulk, no count line; no read legend (user 2026-12-07 comment). Sketch: BRIEF.md last section of page 9.
  The simulator's second arrow runs under the top row (above where the red dashed lines start), because the green arc
  already uses the space above the top row and the two paths would otherwise cross.
"""
from slidekit import S, page, write_page, tag, cellc, lib, SIZES

W, H = 1200, 510
s = S("sim-validation", W, H)

# grid: column centers, row extents ---------------------------------------------------------------------------------
C1, C2 = 470, 760                 # 演化樹 column, bulk 定序 column
CW1, CW2 = 180, 220               # cell widths
TOP = (88, 254)                  # simulated row cells
BAND = (326, 506)                 # real-tumour band
BOT = (342, 498)                  # real row cells
ARC_Y = 70                        # green arc height (above the top row)
UNDER_Y = 264                     # simulator's second arrow (under the top row)


def chip(x, y, w, h, col):
    """Tool block as on page 6: tinted fill, left color bar, no frame."""
    s.rect(x, y, w, h, col, None, r=10, op=0.16)
    s.rect(x, y, 6, h, col, None, r=2)


def tree(x, y, shape, sc=1.0):
    """Mini clone tree (ICONS 演化樹): root grey, subclones colored; same color = same clone. shape: (parent, dx, dy, color)."""
    pos = {0: (x, y)}
    for i, (par, dx, dy, col) in enumerate(shape, start=1):
        px, py = pos[par]
        pos[i] = (px + dx * sc, py + dy * sc)
        s.line(px, py, *pos[i], "line2", 2.5 * sc)
    s.circle(x, y, 10 * sc, "panel3", "ink2", 2)
    for i, (_, _, _, col) in enumerate(shape, start=1):
        s.circle(*pos[i], 9 * sc, col, "ink2", 1.5)


def dice(x, y, r=14):
    """ICONS 隨機步驟."""
    s.rect(x - r, y - r, 2 * r, 2 * r, "on", "ink2", r=4, sw=2)
    for dx, dy in [(-.45, -.45), (.45, .45), (0, 0), (-.45, .45), (.45, -.45)]:
        s.circle(x + dx * r, y + dy * r, 2.6, "ink2")


def ok(x, y):
    """Green check (ICONS 通過)."""
    s.path(f"M{x - 11} {y} L{x - 3} {y + 9} L{x + 12} {y - 10}", "c4", 5)


def notcmp(x, y):
    """Red cross on the dashed line + 沒比 to its right (ICONS 不通過)."""
    s.rect(x - 17, y - 17, 34, 34, "paper", None, r=6)
    s.xmark(x, y, 11, "mut", 4.5)
    s.text(x + 26, y + 8, "沒比", "h", "start", "mut")


def head(x, y, ang_deg, c, size=9):
    """Arrow head pointing along ang_deg (0 = right, 90 = down)."""
    import math
    a = math.radians(ang_deg)
    bx, by = x - size * math.cos(a), y - size * math.sin(a)
    s.poly([(x, y), (bx + size * .6 * math.sin(a), by - size * .6 * math.cos(a)),
            (bx - size * .6 * math.sin(a), by + size * .6 * math.cos(a))], c)


SNV_AT = (0.2, 0.5, 0.8)            # three SNV positions along the reads


def reads(x0, y0, w, rows, gap=30):
    """ICONS read: thin black line per read; filled red dot = carries the SNV, hollow red ring = does not."""
    for i, (a, b, st) in enumerate(rows):
        y = y0 + i * gap
        s.line(x0 + a * w, y, x0 + b * w, y, "ink", 3.5)
        covered = [p for p in SNV_AT if a <= p <= b]
        for p, v in zip(covered, st):
            s.circle(x0 + p * w, y, 7.5, "mut" if v else "on", "mut", 2.5)


SHAPE = [(0, -28, 32, "c1"), (0, 28, 32, "c2"), (1, 0, 32, "c3")]
REAL = [(0, 0, 30, "c5"), (1, -28, 30, "c6"), (1, 28, 30, "c4")]   # a different shape: real trees vary
SIM_READS = [(0.0, 0.62, (1, 0)), (0.12, 0.95, (0, 1, 1)), (0.38, 1.0, (1, 0))]
REAL_READS = [(0.08, 0.9, (1, 0, 0)), (0.0, 0.58, (0, 1)), (0.3, 1.0, (0, 1))]

# pill + column headers ---------------------------------------------------------------------------------------------
tw = lib.width("文獻整理", SIZES["s"]) + 24
tag(s, W - 8 - tw, 24, "文獻整理", kind="lit")
s.text(C1, 32, "演化樹", "big", "middle", "ink")
s.text(C2, 32, "bulk 定序", "big", "middle", "ink")

# real-tumour band + the four cells ---------------------------------------------------------------------------------
s.rect(4, BAND[0], W - 8, BAND[1] - BAND[0], "panel2", None, r=14, op=0.7)
s.text(28, (BAND[0] + BAND[1]) / 2 + 8, "真實腫瘤", "h", "start", "ink")
for cx, cw in ((C1, CW1), (C2, CW2)):
    s.rect(cx - cw / 2, TOP[0], cw, TOP[1] - TOP[0], "panel", "line", r=14, sw=1.5)
    s.rect(cx - cw / 2, BOT[0], cw, BOT[1] - BOT[0], "on", "line", r=14, sw=1.5)

# top left: simulated (truth) tree; top right: simulated bulk -------------------------------------------------------
TREE_Y = TOP[0] + 22
tree(C1, TREE_Y, SHAPE, sc=1.4)
s.text(C1, TOP[1] - 12, "模擬樹（真值）", "h", "middle", "ink")
RW = 180
RX0 = C2 - RW / 2
READ_Y = TOP[0] + 42
reads(RX0, READ_Y, RW, SIM_READS)
s.text(C2, TOP[1] - 12, "模擬 bulk", "h", "middle", "ink")

# bottom row: real tumour tree (different shape), real bulk (different reads) ---------------------------------------
tree(C1, BOT[0] + 20, REAL, sc=1.4)
s.text(C1, BOT[1] - 10, "真實腫瘤樹", "h", "middle", "ink")
reads(RX0, BOT[0] + 40, RW, REAL_READS)
s.text(C2, BOT[1] - 10, "真實 bulk", "h", "middle", "ink")

# left: patients -> 取參數 -> simulator ------------------------------------------------------------------------------
PX, PY = 80, 170
for (dx, dy), c in zip([(0, 0), (-23, -13), (23, -13), (-23, 13), (23, 13), (0, -26), (0, 26)],
                       ["#2EA57F", "#8456C4", "#D8A31E", "#2EA57F", "#2EA57F", "#D8A31E", "#8456C4"]):
    cellc(s, PX + dx, PY + dy, c, r=12)
s.text(PX, PY + 66, "TRACERx 病人", "h", "middle", "ink")
SX0, SX1, SY0, SY1 = 200, 350, 96, UNDER_Y + 14
s.arrow(PX + 44, PY, SX0 - 4, PY, c="ink2", sw=2.5, head=9)
s.text((PX + 44 + SX0) / 2, PY - 14, "取參數", "s", "middle", "ink2")
chip(SX0, SY0, SX1 - SX0, SY1 - SY0, "c2")
SC = (SX0 + SX1) / 2 + 3
s.text(SC, 150, "模擬器", "h", "middle", "ink")
s.text(SC, 180, "CONIPHER 等", "s", "middle", "ink2")
dice(SX0 + 30, 226)
s.text(SX0 + 52, 233, "隨機產生", "s", "start", "ink2")

# simulator -> top left (straight) and -> top right (under the top row, into the cell's left side)
NODE_Y = TREE_Y + 32 * 1.4
s.arrow(SX1 + 2, NODE_Y, C1 - CW1 / 2 - 4, NODE_Y, c="ink2", sw=2.5, head=9)
VX = C2 - CW2 / 2 - 30
s.path(f"M{SX1 + 2} {UNDER_Y} H{VX - 14} Q{VX} {UNDER_Y} {VX} {UNDER_Y - 14} "
       f"V{READ_Y + 44} Q{VX} {READ_Y + 30} {VX + 14} {READ_Y + 30} H{C2 - CW2 / 2 - 10}", "ink2", 2.5)
head(C2 - CW2 / 2 - 2, READ_Y + 30, 0, "ink2")

# right: simulated bulk -> 建樹軟體 -> reconstructed tree -------------------------------------------------------------
RC0 = C2 + CW2 / 2 + 26
RCW = lib.width("建樹軟體", SIZES["h"]) + 30
YM = READ_Y + 30
s.arrow(C2 + CW2 / 2 + 2, YM, RC0 - 4, YM, c="ink2", sw=2.5, head=9)
chip(RC0, YM - 28, RCW, 56, "c5")
s.text(RC0 + RCW / 2 + 3, YM + 8, "建樹軟體", "h", "middle", "ink")
RTX = 1100
RTY = TOP[0] + 44
s.arrow(RC0 + RCW + 2, YM, RTX - 46, YM, c="ink2", sw=2.5, head=9)
tree(RTX, RTY, SHAPE, sc=1.1)
s.text(RTX, RTY + 108, "重建樹", "h", "middle", "ink")

# green arc: reconstructed tree -> back over the top row -> truth tree ----------------------------------------------
R = 18
s.path(f"M{RTX} {RTY - 16} V{ARC_Y + R} Q{RTX} {ARC_Y} {RTX - R} {ARC_Y} "
       f"H{C1 + R} Q{C1} {ARC_Y} {C1} {ARC_Y + R} V{TREE_Y - 28}", "c4", 3)
head(C1, TREE_Y - 18, 90, "c4", 11)
ok(872, ARC_Y - 20)
s.text(892, ARC_Y - 14, "有驗證：重建能力", "h", "start", "c4")

# red dashed: never compared ----------------------------------------------------------------------------------------
s.line(C1, UNDER_Y + 10, C1, BOT[0] - 4, "mut", 3, dash=True)
s.line(C2, TOP[1] + 4, C2, BOT[0] - 4, "mut", 3, dash=True)
NY = (UNDER_Y + BOT[0]) / 2 + 4
notcmp(C1, NY)
notcmp(C2, NY)

TITLE = "CONIPHER 等模擬器只驗證重建，沒比模擬資料像不像真實腫瘤"
NOTES = ("這頁整理論文和程式，以 CONIPHER 為例。左邊是 TRACERx 的肺癌病人，模擬器從這些病人取參數，"
         "隨機產生兩樣東西：上左是模擬樹，也就是真值；上右是模擬 bulk 定序資料。"
         "read 上的紅點是帶這個 SNV，空心圈是沒帶。"
         "模擬 bulk 交給建樹軟體，得到重建樹，綠線拉回去和模擬樹比對，這是論文有驗證的重建能力。"
         "下面淡底是真實腫瘤，一樣有演化樹和 bulk 定序資料。"
         "但兩條紅色虛線都沒比：沒人檢查模擬樹像不像真實腫瘤樹，也沒檢查模擬 bulk 像不像真實 bulk。")

write_page("sim-validation", page("sim-validation", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
