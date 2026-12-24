"""ccf-nested (2026-12-13 rev: user 「改成用兩個克隆來表示」「並順便附上ccf數字」 -> trunk ring removed, CCF numbers added; then 「再多加灰色一層表示還有另一個clone ccf 1.0」 -> grey CCF 1.0 layer): two clones with CCF 0.8 and 0.5 among 10 cancer cells, pure picture, no text
(user 2026-12-13: 「幫我在報告中多畫一頁ccf 0.8和0.5的兩個clone在真實腫瘤細胞比例的示意圖，純圖案，沒有文字」).

Left: 10 cancer cells in nested ellipses (ICONS.md 一層套一層的細胞群): yellow = all 10 (trunk), green = 8 (CCF 0.8),
purple = 5 inside the green (CCF 0.5). Cell fill = the deepest clone it carries. 0.8 + 0.5 > 1, so nested.
Right: the same as a vertical linear tree (grey normal -> yellow trunk -> green -> purple, two-data style), each
cancer node with a 10-cell row: filled cells = cells carrying that clone (10, 8, 5).
"""
from slidekit import S, page, write_page

W, H = 1200, 600
s = S("ccf-nested", W, H)

CR = 40                                  # cell radius
G, A, B = "unphased", "c1", "c2"               # CCF 1.0 grey, CCF 0.8 green, CCF 0.5 purple


def cell(x, y, col, r=CR):
    s.circle(x, y, r, col, "cellline", 2)


# ---- left: nested cell groups ---------------------------------------------------------------------------
# outer grey layer = third clone, CCF 1.0 (all 10 cancer cells); 2 cells carry only this clone (grey)
s.raw('<ellipse cx="350" cy="300" rx="335" ry="285" fill="#EEF0EF" stroke="#9AA3AE" stroke-width="6"/>')
s.raw('<ellipse cx="400" cy="300" rx="265" ry="225" fill="#E3F3EC" stroke="#2EA57F" stroke-width="6"/>')
s.raw('<ellipse cx="450" cy="300" rx="175" ry="150" fill="#EFE7F8" stroke="#8456C4" stroke-width="6"/>')
for x, y in [(400, 245), (500, 245), (350, 350), (450, 350), (550, 350)]:   # 5 cells: CCF 0.5
    cell(x, y, B)
for x, y in [(220, 195), (190, 300), (220, 405)]:                          # 3 more: CCF 0.8
    cell(x, y, A)
for x, y in [(80, 235), (80, 365)]:                                        # 2 cells without either clone
    cell(x, y, G)

# ---- right: two clones as a linear tree, each with a 10-cell row and its CCF --------------------------------
TX, NR = 740, 36
NODES = [(110, G, 10, "CCF 1.0"), (300, A, 8, "CCF 0.8"), (490, B, 5, "CCF 0.5")]
for (y0, *_), (y1, *_) in zip(NODES, NODES[1:]):
    s.line(TX, y0 + NR, TX, y1 - NR, "line2", 6)
RX0, RR, RSTEP = 810, 13, 30
for y, col, k, lab in NODES:
    s.circle(TX, y, NR, col, "cellline", 2)
    for i in range(10):
        cx = RX0 + RR + i * RSTEP
        if i < k:
            s.circle(cx, y, RR, col, "cellline", 1.5)
        else:
            s.circle(cx, y, RR, "on", "line2", 2, dash=True)
    s.text(RX0 + 5 * RSTEP, y + 58, lab, "big", "middle", "ink2" if col == G else col)

TITLE = "CCF 0.8 和 0.5 的兩個 clone：套疊在一起"
NOTES = ("左邊是十顆癌細胞，畫三個 clone。灰色最外圈是 CCF 1.0 的 clone，十顆都帶它的突變。"
         "綠色圈裡有八顆，是 CCF 0.8 的 clone，十顆裡有八顆。紫色圈裡有五顆，是 CCF 0.5 的 clone，十顆裡有五顆。"
         "因為 0.8 加 0.5 大於 1，綠色和紫色不可能是兄弟，紫色的五顆一定落在綠色的八顆裡面。"
         "所以紫色細胞同時帶三個 clone 的突變，綠色細胞帶灰色和綠色的，外圍兩顆只帶灰色的。"
         "右邊是同一件事的演化樹：灰色接綠色再接紫色，一條直線；旁邊十個小圓塗色的就是帶這個 clone 的細胞。")

write_page("ccf-nested", page("ccf-nested", TITLE, s, notes=NOTES))
