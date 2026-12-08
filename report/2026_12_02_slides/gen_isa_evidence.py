"""12-02 deck page 3 (isa-evidence), copied from tree_recon_basics page 17 on 2026-11-25; clone letters -> numbers 1-8
(1=2D6, 2=2E6, 3=3E4, 4=SC14, 5=SC24, 6=SC28, 7=SC6, 8=SC9; letters were A=2D6 B=2E6 C=SC14 D=SC28 E=SC24 F=SC9 G=SC6 H=3E4,
report/2026_11_11_slides/OUTLINE.md).
Original docstring: HG008 -- the main clone's SNV1 is on HP1, and all 8 descendant clones keep it on HP1.

Redrawn 2026-11-24 (user sketch A: one real SNV on the real HG008 tree; single-cell panel removed).
Numbers switched to whole genome 2026-11-24 (user: 不是1+1區的，我要整體的): lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance/.
Redrawn again 2026-11-24 (user: use the fixed tree shape) -> page-17 linear tree.
SNV1 = chr11:29,255,159 (copy number 1+1 in every clone), a main clone SNV called in all 8 clones; HiPhase + anchors
put it on hap1 in 8 of 8 clones (lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance/tables/snv_hap.tsv). It is one of
669 main clone SNVs with the same property (8/8 oriented, all hap1, PURPLE 1+1 in all carriers, agrees with GIAB).
Totals (tables/summary.tsv): main clone SNVs with HP in >= 2 clones: 2,433 / 2,482 same HP (98.0%, chance 6.2%).
Tree shape: lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/clades_vaf0.25_qual20.tsv, leaf order
3E4, SC6, 2D6, 2E6, SC24, SC9, SC14, SC28 (clone names stay off the page, T-3).
Drawing language from page 15 (gen_isa.py): cell = circle, HP1 blue bar, HP2 orange bar, green star = SNV1.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 510
s = S("isa-evidence", W, H)

# tree: the fixed HG008 reference-tree shape of the 11-11 / 11-18 decks (2026_11_18_slides/gen_ref.py clone_tree):
# common ancestor = main clone at the top; clone line H (3E4) down-left, dashed; G A B down-right, then E F, then C D.
# Each circle holds that group's two chromosomes; SNV1 is on HP1 in every line (snv_hap.tsv: all 8 lines hap 1).
s.rect(0, 0, W, 414, "panel", r=12)
s.text(24, 36, "HG008 參考樹（全基因組）", "h", "start", "ink")
tag(s, W - 130, 34, "實際結果", "real")
R = 36
root, gH, g2, g3, g4 = (340, 86), (150, 196), (540, 196), (540, 290), (540, 380)
s.arrow(root[0] - 28, root[1] + 24, gH[0] + 20, gH[1] - 32, c="line2", sw=4, head=11)
s.arrow(root[0] + 28, root[1] + 24, g2[0] - 20, g2[1] - 32, c="c1", sw=4, head=11)
s.arrow(g2[0], g2[1] + R, g3[0], g3[1] - R, c="c2", sw=4, head=11)
s.arrow(g3[0], g3[1] + R, g4[0], g4[1] - R, c="c3", sw=4, head=11)


def group(xy, tint, dashed=False):
    x, y = xy
    if tint:
        s.circle(x, y, R, tint, None, op=0.16)
    s.circle(x, y, R, None if tint else "on", "cellline", 2.2, dash=dashed)
    s.bar(x - 26, y - 9, 52, "hp1", 9)
    s.bar(x - 26, y + 9, 52, "hp2", 9)
    s.star(x - 9, y - 9, 9, "c1")


group(root, None)
s.text(root[0] - R - 14, root[1] - 2, "main clone", "b", "end", "ink")
s.text(root[0] - R - 14, root[1] + 22, "（共同祖先）", "s", "end", "ink2")
s.star(root[0] + R + 22, root[1] - 6, 10, "c1")
s.text(root[0] + R + 40, root[1] + 1, "SNV1 在 HP1 發生", "b", "start", "ink")

group(gH, None, dashed=True)
s.text(gH[0], gH[1] + R + 26, "3 號株", "b", "middle", "ink")
s.text(gH[0] - 50, gH[1] + R + 60, "✓", "big", "start", "stok")
s.text(gH[0] - 16, gH[1] + R + 58, "1／1 株在 HP1", "s", "start", "ink")

for xy, tint, lab, n in [(g2, "c1", "1、2、7 號株", 3), (g3, "c2", "5、8 號株", 2), (g4, "c3", "4、6 號株", 2)]:
    group(xy, tint)
    s.text(xy[0] - R - 14, xy[1] + 7, lab, "b", "end", "ink")
    s.text(xy[0] + R + 20, xy[1] + 10, "✓", "big", "start", "stok")
    s.text(xy[0] + R + 56, xy[1] + 8, f"SNV1 在 HP1：{n}／{n} 株", "b", "start", "ink")

# legend (right column)
LX = 920
s.bar(LX, 110, 40, "hp1", 12)
s.text(LX + 52, 117, "HP1", "s", "start", "hp1")
s.bar(LX, 150, 40, "hp2", 12)
s.text(LX + 52, 157, "HP2", "s", "start", "hp2")
s.star(LX + 20, 190, 11, "c1")
s.text(LX + 52, 197, "SNV1（main clone 的", "s", "start", "c1")
s.text(LX + 52, 221, "一個 SNV）", "s", "start", "c1")
s.text(LX, 262, "株＝單細胞衍生 clone", "s", "start", "ink2")
s.text(LX, 286, "（共 8 株，long read）", "s", "start", "ink2")
s.circle(LX + 12, 322, 11, "on", "cellline", 2, dash=True)
s.text(LX + 32, 328, "沒帶綠箭頭那批 SNV 的一株", "s", "start", "ink2")
s.text(LX, 364, "圓與箭頭的顏色＝不同分支", "s", "start", "ink2")

# not just SNV1 -----------------------------------------------------------------------------------------------
Y = 426
s.rect(0, Y, W, H - Y, "panel", r=12)
s.star(40, Y + 34, 12, "c1")
s.text(64, Y + 44, "不只 SNV1：97.7% 各株同一條 HP", "big", "start", "ink")
s.text(64, Y + 72, "全基因組 main clone SNV：3,158／3,232 個；各株隨機選 HP 時平均只有 6.6%", "s", "start", "ink2")
s.rect(770, Y + 14, 410, 56, "hl", r=8)
s.text(788, Y + 50, "✓", "big", "start", "stok")
s.text(826, Y + 49, "diplosim 採用 ISA：有實測支持", "b", "start", "ink")

TITLE = "HG008：main clone 的 SNV1 在 HP1，8 株後代也都在 HP1"
NOTES = ("這頁是上週報告的那棵樹：用上一頁的轉換方法，同一個 main clone SNV 在 8 株後代都落在 HP1。"
         "左邊是之前報告過的 HG008 參考樹：最上面是 main clone，也就是 8 株的共同祖先；往左下分出 3 號株，往右下是 1、2、7 號株，再往下是 5、8 號株，最後是 4、6 號株。"
         "每個圓裡畫兩條染色體，藍色 HP1、橘色 HP2。我們挑 main clone 的一個 SNV 當例子，叫 SNV1，它在藍色的 HP1。"
         "往下看每一群：3 號的 1 株、1 2 7 號的 3 株、5 8 號的 2 株、4 6 號的 2 株，8 株全部都帶著 SNV1，而且都在藍色 HP1。"
         "下面這列說明不是只有 SNV1 這樣：全基因組能在至少兩株判斷 HP 的 main clone SNV 有 3,232 個，其中 3,158 個在每一株都是同一條，97.7%；"
         "如果每一株隨機選 HP，平均只會有大約 7%。"
         "所以 diplosim 讓 SNV 留在發生的那條 HP、後代一起繼承，有實測支持。"
         "這是支持，不是證明：大約 59% 的 main clone SNV 判斷不出 HP，沒算進去，其中可能包含 LOH 這類會打破假設的區段；HP1 只是組裝給的編號，不是爸爸或媽媽那條。")

write_page("isa-evidence", page("isa-evidence", TITLE, s, notes=NOTES))
