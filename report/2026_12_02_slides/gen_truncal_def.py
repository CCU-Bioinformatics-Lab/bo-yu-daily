"""12-02 deck page 5 (truncal-def): truncal 比例 = SNVs on the MRCA / all SNVs. Picture only (user 2026-11-28).

Shared example tree (E-1): main -> A -> B, linear; MRCA (main clone) carries 6 SNVs (truncal), subclone A adds 2,
subclone B adds 2 (subclonal). 6 / 10 = 0.6. Demo numbers only; the notes say so (user asked for no 示意 tag).
Top: MRCA large white circle with 6 red stars -> subclone (c1) with its 2 new stars -> subclone (c2) with 2 new
stars (same look as page 7 cancer-process). Subclones show only their NEW stars (pale stars mean weak call in
ICONS.md, so inherited stars are not drawn pale).
Bottom: the 10 stars in one row. Each star sits on a chip in the colour of the circle it came from (white = MRCA,
c1, c2), brackets mark truncal (6) and subclonal (4); next to it 6 ÷ 10 = 0.6.
Only text on the figure: MRCA, subclone, truncal, subclonal, 6 ÷ 10 = 0.6.
Truth vs observation (Dentro 2021, LOH, matched normal) moved to the notes.
Previous versions: scratchpad gen_truncal_def.before_verify.py, gen_truncal_def.before_simple.py.
"""
from slidekit import S, page, write_page

W, H = 1200, 500
s = S("truncal-def", W, H)

TY = 150                                   # tree row
MX, MR = 250, 118                          # MRCA
SUB = [(640, "c1"), (960, "c2")]
SR = 74

# MRCA with 6 truncal stars ---------------------------------------------------------------------------------------
s.circle(MX, TY, MR, "on", "ink", 4)
for r, dy in enumerate((-28, 30)):
    for k in range(3):
        s.star(MX + (k - 1) * 58, TY + dy, 22)
s.text(MX, TY + MR + 44, "MRCA", "big", "middle", "ink")

# subclones, each with its 2 new stars -----------------------------------------------------------------------------
prev_x, prev_r = MX, MR
for x, col in SUB:
    s.arrow(prev_x + prev_r + 14, TY, x - SR - 16, TY, c="ink2", sw=5, head=18)
    s.circle(x, TY, SR, col, None, op=0.22)
    s.circle(x, TY, SR, None, col, 5)
    for j in range(2):
        s.star(x + (j - 0.5) * 44, TY, 20)
    s.text(x, TY + SR + 44, "subclone", "h", "middle", "ink")
    prev_x, prev_r = x, SR

# the 10 stars in one row ------------------------------------------------------------------------------------------
RY, CH, GAP, GG = 400, 54, 8, 28           # row centre y, chip side, gap, gap between the two groups
x = 96
spans = {}
for grp, chips in [("truncal", ["on"] * 6), ("subclonal", ["c1", "c1", "c2", "c2"])]:
    x0 = x
    for col in chips:
        if col == "on":
            s.rect(x, RY - CH / 2, CH, CH, "on", "ink", r=10, sw=3)
        else:
            s.rect(x, RY - CH / 2, CH, CH, col, None, r=10, op=0.22)
            s.rect(x, RY - CH / 2, CH, CH, None, col, r=10, sw=3)
        s.star(x + CH / 2, RY, 19)
        x += CH + GAP
    spans[grp] = (x0, x - GAP)
    x += GG

for grp, col in [("truncal", "mut"), ("subclonal", "ink2")]:
    x1, x2 = spans[grp]
    y = RY + CH / 2 + 12
    s.path(f"M{x1 + 2} {y} L{x1 + 2} {y + 12} L{x2 - 2} {y + 12} L{x2 - 2} {y}", col, 3)
    s.text((x1 + x2) / 2, y + 50, grp, "h", "middle", col)

# 6 ÷ 10 = 0.6, drawn large (scaled group, so it is not in the overlap boxes) -------------------------------------
FX = (spans["subclonal"][1] + W) / 2 + 10
s.raw(f'<g transform="translate({FX:.1f},{RY + 19:.1f}) scale(1.75)">'
      '<text x="0" y="0" class="big" text-anchor="middle">'
      '<tspan style="fill:var(--mut)">6</tspan> ÷ 10 = 0.6</text></g>')

TITLE = "truncal 比例：MRCA 帶的 SNV 占全部的比例"
NOTES = ("先講結論：truncal 比例，就是 MRCA 帶的 SNV，除以全部 SNV。"
         "MRCA 是所測癌細胞的共同祖先，這是論文的定義。"
         "圖上 MRCA 帶 6 個紅星；第一個 subclone 多 2 個，第二個再多 2 個。"
         "下面把 10 個星排成一排：6 個 truncal，4 個 subclonal。6 除以 10，等於 0.6。"
         "這些是示意數字，不是實測。這是真值的定義。"
         "真實資料只有一個 bulk 樣本時，例如 PCAWG，算的是 clonal 除以全部，常比真值高："
         "Dentro 2021 的 5 例前列腺，26% 的 subclonal 看起來像 clonal。這是論文結果。"
         "LOH 刪掉 truncal 突變時，比例會偏低。"
         "胚胎早期、正常組織也有的突變，會被 matched normal 扣掉，這是推論。"
         "下一頁看真實腫瘤的範圍。")

write_page("truncal-def", page("truncal-def", TITLE, s, notes=NOTES))
