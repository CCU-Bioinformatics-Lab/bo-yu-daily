"""12-09 deck page 1 (overview): where the HG008 long read data come from.

Left: patient tumor -> Liss lab culture. Top path: passage 13 -> NIST culture -> single cells picked -> 8 clones
-> 8 PacBio files (one file = one clone). Bottom path: passage 23, one big mixed batch -> 3 bulk files
(mean depth ONT 45x, ONT ultra-long 39x, PacBio HiFi 79x). Facts and sources: BRIEF.md "事實與來源".
Cell colors are illustrative (示意); the mixed colors do not stand for the 8 clones.
"""
import random

from slidekit import S, page, write_page, tag, dish, cellc, docfile, CLONE_COLORS, CLONE_MEAN_DEPTH, MIX, BULK, lib

W, H = 1200, 510
s = S("overview", W, H)
tag(s, W - 92, 34, "示意", "demo")

# left: patient tumor -> Liss lab culture --------------------------------------------------------------------------
rng = random.Random(9)
tumor_cols = ["c1", "c2", "c3", "c5", "c6"]
s.cluster(65, 250, 45, 40, lambda u, v: rng.choice(tumor_cols), r=8)
s.text(65, 320, "病人腫瘤", "b", "middle", "ink")
s.arrow(118, 250, 186, 250, c="ink2", sw=4, head=12)
s.text(152, 236, "取出培養", "s", "middle", "ink2")
dish(s, 195, 200, 110, 100, [MIX[i % len(MIX)] for i in range(9)], r=11)
s.text(250, 326, "Liss lab 培養", "b", "middle", "ink")

# top path: passage 13 -> NIST -> single cells -> 8 clones -> 8 PacBio files ----------------------------------------
Y1 = 130
s.path(f"M305 222 L325 222 L325 {Y1}", c="ink2", sw=4)
s.arrow(325, Y1, 420, Y1, c="ink2", sw=4, head=12)
s.text(372, Y1 - 12, "第 13 代", "s", "middle", "ink2")
dish(s, 425, 95, 90, 70, [MIX[i % len(MIX)] for i in range(4)], r=11)
s.text(470, 82, "NIST 再培養", "s", "middle", "ink2")
s.arrow(525, Y1, 615, Y1, c="ink2", sw=4, head=12)
s.text(570, Y1 - 12, "挑單顆細胞", "s", "middle", "ink2")
s.text(691, 86, "8 株", "b", "middle", "ink")
for i in range(8):
    x, y = 640 + (i % 4) * 34, 112 + (i // 4) * 36
    cellc(s, x, y, CLONE_COLORS[i + 1], r=15)
    s.text(x, y + 6, str(i + 1), "n", "middle", "on")
s.text(691, 196, "一株 = 1 顆細胞長成", "s", "middle", "ink")
s.arrow(768, Y1, 816, Y1, c="ink2", sw=4, head=12)
for i in range(8):
    docfile(s, 825 + i * 44, 107, w=36, h=46, band=[CLONE_COLORS[i + 1]])
s.text(997, 186, "PacBio ×8（每株各自定序）", "b", "middle", "ink")
for i in range(8):
    s.text(825 + i * 44 + 18, 214, f"{CLONE_MEAN_DEPTH[i + 1]}×", "n", "middle", "ink")
s.text(997, 240, "平均深度", "s", "middle", "ink2")

# bottom path: passage 23 big mixed batch -> 3 bulk files -----------------------------------------------------------
Y2 = 370
s.path(f"M305 278 L325 278 L325 {Y2}", c="ink2", sw=4)
s.arrow(325, Y2, 420, Y2, c="ink2", sw=4, head=12)
s.text(372, Y2 - 12, "第 23 代", "s", "middle", "ink2")
dish(s, 425, 305, 160, 130, [MIX[(i * 2 + i // 5) % len(MIX)] for i in range(20)], r=11)
s.text(505, 462, "一大瓶混合細胞", "s", "middle", "ink2")
BUS = 300
FX = [720, 900, 1080]
s.path(f"M590 {Y2} L620 {Y2} L620 {BUS} L{FX[-1]} {BUS}", c="ink2", sw=4)
s.text(660, BUS - 12, "整瓶取 DNA", "s", "middle", "ink2")
for x, (plat, depth) in zip(FX, BULK):
    s.arrow(x, BUS, x, 328, c="ink2", sw=4, head=12)
    docfile(s, x - 32, 332, w=64, h=80, band=MIX)
    s.text(x, 440, plat, "s", "middle", "ink")
    s.text(x, 466, depth, "b", "middle", "ink")
s.text(900, 498, "許多細胞混在一起定序", "b", "middle", "ink")
s.text(688, 466, "平均深度", "s", "end", "ink2")

TITLE = "HG008 long read 資料：8 株單細胞株，加上同一批 bulk 的兩種平台"
NOTES = ("這頁看 HG008 的 long read 資料從哪來。病人腫瘤的細胞先在 Liss lab 培養。"
         "上面這條，第 13 代送到 NIST 再培養，挑出單顆細胞各自長成一株，共 8 株，每株各自用 PacBio 定序，平均深度 31 到 47×。"
         "下面這條，第 23 代是一大瓶混合細胞，整瓶取 DNA，做成三份資料，平均深度是 ONT 45×、ONT ultra-long 39×、PacBio HiFi 79×，"
         "每份都是許多細胞混在一起定序。細胞顏色只是示意。")

write_page("overview", page("overview", TITLE, s, notes=NOTES))
print("notes chars:", len(NOTES))
