"""Page 2 (vaf-ccf): why VAF must become CCF, and the conversion in three steps.

Same example as page 1: 10 cells (8 tumour, 2 normal), purity 0.8, copy number 2 (HP1 1 + HP2 1),
SNV1 on HP1 in every tumour cell, VAF 0.4.
  step 1  VAF = SNV copies / all copies          = 8 / 20 = 0.4
  step 2  drop the normal cells' copies (purity) = 8 / 16 = 0.5
  step 3  2 copies per tumour cell, SNV on 1     = 0.5 x 2 = 1.0 -> CCF 100% (8 / 8 cells)
Same as CCF = VAF * (purity*CN + 2*(1-purity)) / (purity * 1) = 0.4 * 2.0 / 0.8 = 1.0. All values 示意.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 640
s = S("vaf-ccf", W, H)
NORMAL = (3, 6)


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


def cell(cx, cy, tumour, r=24, faded=False):
    """A cell with its two copies (HP1 top, HP2 bottom); tumour cells carry SNV1 on HP1."""
    op = .3 if faded else None
    s.circle(cx, cy, r, "c1" if tumour else "normal", "cellline", 1.5, op=op)
    if tumour:
        s.circle(cx, cy, r, "on", None, op=.55 if not faded else .3)
    if faded:
        s.xmark(cx, cy, 15, "ink2", 3)
        return
    s.bar(cx - 14, cy - 7, 28, "hp1", h=7)
    s.bar(cx - 14, cy + 7, 28, "hp2", h=7)
    if tumour:
        s.star(cx, cy - 7, 7)


# 1. why: VAF is not the share of tumour cells ----------------------------------------------
Y1, H1 = 0, 196
s.rect(0, Y1, W, H1, "panel", r=12)
badge(26, Y1 + 30, 1)
s.text(50, Y1 + 38, "為什麼要轉換：建樹要的是「幾成腫瘤細胞帶這個 SNV」", "h")
lx = 40
for j in range(15):
    cx = lx + 10 + j * 15
    if j >= 9:
        s.circle(cx, Y1 + 100, 6, "mut")
    else:
        s.circle(cx, Y1 + 100, 6, "on", "ink2", 1.6)
s.text(lx + 115, Y1 + 140, "VAF 0.4＝6／15 條 read", "t", "middle", "ink")
s.arrow(lx + 250, Y1 + 100, lx + 300, Y1 + 100, c="ink2", sw=3)
s.text(lx + 316, Y1 + 92, "直接讀成", "s")
s.text(lx + 316, Y1 + 122, "4 成腫瘤細胞帶", "t", "start", "ink")
s.xmark(lx + 500, Y1 + 104, 12, "mut", 4)
s.text(lx + 520, Y1 + 112, "錯", "t", "start", "mut")
s.text(lx + 440, Y1 + 152, "單位不一樣：VAF 是 read 比例", "s", "middle", "mut")
s.text(lx + 440, Y1 + 180, "CCF 是腫瘤細胞比例", "s", "middle", "mut")
rx = 640
for k in range(10):
    cell(rx + 20 + k * 50, Y1 + 100, k not in NORMAL, r=21)
s.text(rx + 245, Y1 + 150, "實際：8 顆腫瘤細胞全部帶", "t", "middle", "ink")
s.text(rx + 245, Y1 + 180, "VAF 被正常細胞和另一份 DNA 稀釋", "s", "middle")

# 2. how: three steps --------------------------------------------------------------------
Y2 = 214
s.rect(0, Y2, W, H - Y2, "panel", r=12)
badge(26, Y2 + 30, 2)
s.text(50, Y2 + 38, "怎麼轉換：同一個例子，三步", "h")
tag(s, 1110, Y2 + 36, "示意", "demo")

CW, GAP = 368, 28
FRAC = [
    ("帶突變 SNV 的 copy 份數", "全部細胞的 copy 份數"),
    ("帶突變 SNV 的 copy 份數", "腫瘤細胞的 copy 份數"),
    ("帶突變 SNV 的 copy 份數 ÷ 1", "腫瘤細胞的 copy 份數 ÷ 2"),
]
steps = [
    ("算全部 DNA", "VAF", ""),
    ("扣掉正常細胞", "purity 0.8", ""),
    ("換算成細胞", "copy number 2", ""),
]
for i, (head, knob, frac) in enumerate(steps):
    x = 16 + i * (CW + GAP)
    s.rect(x, Y2 + 60, CW, H - Y2 - 76, "on", "line", r=10, sw=1.5)
    s.circle(x + 24, Y2 + 88, 13, "ink2")
    s.text(x + 24, Y2 + 94, str(i + 1), "s", "middle", "on")
    s.text(x + 46, Y2 + 96, head, "b", "start", "ink")
    s.text(x + CW - 14, Y2 + 96, knob, "s", "end", "ink2")
    if i < 2:
        s.arrow(x + CW + 3, Y2 + 240, x + CW + GAP - 3, Y2 + 240, c="ink2", sw=3)
    for k in range(10):
        cx = x + 64 + (k % 5) * 60
        cy = Y2 + 150 + (k // 5) * 62
        tumour = k not in NORMAL
        if i == 0:
            cell(cx, cy, tumour)
        elif i == 1:
            cell(cx, cy, tumour, faded=not tumour)
        elif tumour:
            s.circle(cx, cy, 24, "c1", "cellline", 1.5)
            s.circle(cx, cy, 24, "on", None, op=.55)
            s.star(cx, cy, 11)
        else:
            s.circle(cx, cy, 24, "normal", "cellline", 1.5, op=.3)
            s.xmark(cx, cy, 15, "ink2", 3)
    # 2026-11-22 comment: spell each step out as a fraction in words ("帶突變 SNV 的 copy 份數 ÷ 全部細胞的 copy 份數")
    num, den = FRAC[i]
    cx = x + CW / 2
    s.text(cx, Y2 + 262, num, "s", "middle", "ink")
    s.line(cx - 150, Y2 + 272, cx + 150, Y2 + 272, "ink", 1.5)
    s.text(cx, Y2 + 294, den, "s", "middle", "ink")
    big = ["8 ÷ 20 = VAF 0.4", "8 ÷ 16 = 0.5", "8 ÷ 8 = CCF 1.0"][i]
    s.text(cx, Y2 + 340, big, "big", "middle", "mut" if i == 2 else "ink")
    sub = ["帶 SNV 的 read 比例", "帶 SNV 的腫瘤 DNA 比例", "每顆 SNV 在 1 份、共 2 份：8／8 顆帶"][i]
    s.text(cx, Y2 + 374, sub, "s", "middle", "mut" if i == 2 else None)

TITLE = "為什麼 VAF 要轉換成 CCF"
NOTES = ("這頁要看的是：建樹要的是「幾成腫瘤細胞帶這個 SNV」，也就是 CCF，但 VAF 量的是幾成 read 帶這個 SNV。"
         "上面這列：VAF 0.4，如果直接讀成四成腫瘤細胞帶，就錯了，因為兩者單位不一樣：VAF 是 read 的比例，CCF 是腫瘤細胞的比例；實際上 8 顆腫瘤細胞全部都帶，"
         "因為 VAF 被正常細胞和另一份沒有突變的 DNA 稀釋了。"
         "下面用同一個例子分三步轉換，每一步都是一個分數。第一步，VAF＝帶突變 SNV 的 copy 份數 8，除以全部細胞的 copy 份數 20，是 0.4。"
         "第二步，用 purity 0.8 扣掉 2 顆正常細胞的 4 份：帶突變 SNV 的 copy 份數 8，除以腫瘤細胞的 copy 份數 16，是 0.5。"
         "第三步，用 copy number 把份數換成細胞數：每顆腫瘤細胞 SNV 只在 1 份，所以 8 份除以 1 是 8 顆帶突變的細胞；每顆腫瘤細胞有 2 份，所以 16 份除以 2 是 8 顆腫瘤細胞。"
         "8 除以 8 是 1.0，也就是 8 顆腫瘤細胞全部都帶，CCF 100%。")

write_page("vaf-ccf", page("vaf-ccf", TITLE, s, notes=NOTES))
