"""12-09 deck page 3 (bulk): the ONT and PacBio bulk files both come from one big mixed culture (Liss lab batch
0823p23, passage 23), so each file holds reads from many cells of many clones mixed together.

Facts: BRIEF.md「事實與來源」(bulk line; docs/tumor_sample.md「HG008」). Depths come from slidekit.BULK.
Cell colors are 示意 only: the mix does not stand for the 8 clones.
"""
import random

from slidekit import S, page, write_page, tag, dish, docfile, MIX, BULK, CLONE_COLORS

W, H = 1200, 410
s = S("bulk", W, H)
rng = random.Random(23)

# left: one big flask of mixed cells -------------------------------------------------------------------------------
DX, DY, DW, DH = 20, 70, 316, 212
cells = [MIX[i % len(MIX)] for i in range(40)]
rng.shuffle(cells)
dish(s, DX, DY, DW, DH, cells, r=15, label="第 23 代：許多細胞混在一起")

# middle: the whole flask goes into one DNA prep -> mixed DNA fragments --------------------------------------------
MY = DY + DH / 2
s.arrow(DX + DW + 14, MY, 478, MY, c="ink2", sw=4, head=13)
s.text((DX + DW + 478) / 2 + 4, MY - 44, "整瓶一起", "s", "middle", "ink2")
s.text((DX + DW + 478) / 2 + 4, MY - 18, "取 DNA", "s", "middle", "ink2")

CX, CY = 572, MY
placed = []
while len(placed) < 22:
    x = CX + rng.uniform(-68, 48)
    y = CY + rng.uniform(-78, 72)
    if ((x + 10 - CX) / 76) ** 2 + ((y - CY) / 84) ** 2 > 1:
        continue
    if any(abs(x - a) < 26 and abs(y - b) < 13 for a, b in placed):
        continue
    placed.append((x, y))
for i, (x, y) in enumerate(placed):
    c = MIX[i % len(MIX)]
    s.raw(f'<path d="M{x:.1f},{y:.1f} q7,-7 14,0 t14,0" fill="none" stroke="{c}" stroke-width="5" stroke-linecap="round"/>')
s.text(CX, CY + 118, "混合 DNA", "s", "middle", "ink2")

# right: two groups of files; every file band is many colors = many cells -------------------------------------------
GX, GW = 724, W - 724
FW, FH = 88, 108
s.rect(GX, 50, GW, 176, "panel", r=12)
s.rect(GX, 246, GW, 154, "panel", r=12)
tag(s, W - 72, 32, "示意", "demo")

ont = [(n, d) for n, d in BULK if n.startswith("ONT")]
pac = [(n, d) for n, d in BULK if n.startswith("PacBio")]
for i, (n, d) in enumerate(ont):
    cx = GX + 120 + i * 230
    docfile(s, cx - FW / 2, 66, FW, FH, band=MIX)
    s.text(cx, 206, f"{n} {d}", "b", "middle", "ink")
for n, d in pac:
    cx = GX + GW / 2
    docfile(s, cx - FW / 2, 258, FW, FH, band=MIX)
    s.text(cx, 390, f"{n} {d}", "b", "middle", "ink")
s.text(GX + 16, 390, "數字＝平均深度", "s", "start", "ink2")

s.arrow(CX + 104, CY - 34, GX - 10, 138, c="ink2", sw=4, head=13)
s.arrow(CX + 104, CY + 34, GX - 10, 322, c="ink2", sw=4, head=13)
s.text(CX + 118, CY + 8, "定序", "s", "middle", "ink2")

TITLE = "兩份 bulk：同一瓶許多細胞混在一起定序"
NOTES = ("這頁是兩份 bulk 資料。左邊是一大瓶細胞，是培養到第 23 代的同一批，裡面有很多不同克隆的細胞混在一起，"
         "顏色只是示意。整瓶細胞一起取 DNA，所以中間這堆 DNA 片段是各種細胞的 DNA 混在一起。"
         "接著拿去定序，右上是 ONT，平均深度是一般的 45× 和 ultra-long 的 39×，兩次定序用的是同一批細胞；右下是 PacBio HiFi，平均深度 79×。"
         "每份資料圖示下面的色條都是多色，意思是這份資料的 reads 來自許多細胞。")

write_page("bulk", page("bulk", TITLE, s, notes=NOTES))
