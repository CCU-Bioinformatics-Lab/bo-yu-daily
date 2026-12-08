"""Page 2 (hp-flow): how the 8 clones' own HP labels become one shared frame before the 97.7% comparison.

Zero-text page (user 2026-11-25): only numbers and symbols on the figure; the one exception is the minimal
legend under panel 6 (轉換後／原始／隨機). Sketch: BRIEF.md "第 2 頁 hp-flow".
Clone numbers 1-8: 1=2D6, 2=2E6, 3=3E4, 4=SC14, 5=SC24, 6=SC28, 7=SC6, 8=SC9 (BRIEF.md).
Facts:
- Example SNV chr10:48,025,289: clone 1 GT 1|0, clone 5 GT 0|1 (BRIEF.md; lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/).
  Panel 4: 6/6 anchors agree in both clones is real (2026-11-24 snv_hap.tsv, n_anchors=6, anchors_agree=6, hap=1); dot positions are a sketch.
- Tree branch SNV counts: lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/pattern_summary_vaf0.25_qual0.tsv
  (all 8 = 7,969; 7 without 3E4 = 411; 2D6,2E6,SC14,SC24,SC28,SC9 = 20; 2D6,2E6 = 59; SC14,SC24,SC28,SC9 = 22;
  SC14,SC28 = 145; SC24,SC9 = 44).
- 3,232 main clone SNVs: converted 97.7%, raw GT 55.3%, chance 6.6% (2026-11-25_hp_label_origin/README.md).
"""
from slidekit import S, page, write_page

W, H = 1200, 510
s = S("hp-flow", W, H)

PW, GAP = 370, 45
XS = [0, PW + GAP, 2 * (PW + GAP)]
R1, R2 = (0, 245), (275, 510)


def panel(x, row):
    s.rect(x, row[0], PW, row[1] - row[0], "panel", r=12)


def clone(x, y, n, r=18):
    s.circle(x, y, r, "normal", "cellline", 2)
    s.text(x, y + 6, str(n), "n", "middle", "ink")


for row in (R1, R2):
    for x in XS:
        panel(x, row)
# arrows between panels; row 1 -> row 2 bends through the gap between rows
for row in (R1, R2):
    yc = (row[0] + row[1]) / 2
    for x in XS[:2]:
        s.arrow(x + PW + 6, yc, x + PW + GAP - 6, yc, c="ink2", sw=4, head=12)
s.path(f"M{XS[2] + PW / 2} {R1[1] + 2} L{XS[2] + PW / 2} 260 L{PW / 2} 260", c="ink2", sw=4)
s.arrow(PW / 2, 260, PW / 2, R2[0] - 2, c="ink2", sw=4, head=10)

# 1. eight clones ----------------------------------------------------------------------------------------------
for i in range(8):
    clone(65 + (i % 4) * 80, 85 + (i // 4) * 80, i + 1, r=30)


# 2. each clone phased on its own: same block, labels differ ---------------------------------------------------
def two_lines(x0, x1, y, c_top="panel3", c_bot="panel3", h=10):
    s.bar(x0, y - 11, x1 - x0, c_top, h)
    s.bar(x0, y + 11, x1 - x0, c_bot, h)


X2 = XS[1]
for y, n, top, gt in [(70, 1, True, "1|0"), (175, 5, False, "0|1")]:
    clone(X2 + 34, y, n, r=22)
    two_lines(X2 + 70, X2 + 280, y)
    s.star(X2 + 175, y - 11 if top else y + 11, 12, "mut")
    s.text(X2 + 325, y + 7, gt, "n", "middle", "ink")
s.text(X2 + 325, 130, "≠", "big", "middle", "mut")

# 3. reference tree, numbers = SNVs on that branch ----------------------------------------------------------------
X3 = XS[2]
leaf_order = [3, 7, 1, 2, 4, 6, 5, 8]
LX = {n: X3 + 28 + i * 44 for i, n in enumerate(leaf_order)}
LY = 222


def mid(a, b):
    return (a + b) / 2


C = (mid(LX[1], LX[2]), 160)
E = (mid(LX[4], LX[6]), 182)
F = (mid(LX[5], LX[8]), 182)
D = (mid(E[0], F[0]), 145)
B = (mid(C[0], D[0]), 114)
A = (mid(LX[7], B[0]), 78)
ROOT = (mid(LX[3], A[0]), 40)


def join(p, kids):
    xs = [k[0] for k in kids]
    s.line(min(xs), p[1], max(xs), p[1], c="ink2", sw=3)
    for k in kids:
        s.line(k[0], p[1], k[0], k[1], c="ink2", sw=3)


leaf = {n: (LX[n], LY - 16) for n in LX}
join(ROOT, [leaf[3], A])
join(A, [leaf[7], B])
join(B, [C, D])
join(C, [leaf[1], leaf[2]])
join(D, [E, F])
join(E, [leaf[4], leaf[6]])
join(F, [leaf[5], leaf[8]])
for node, num in [(ROOT, "7,969"), (A, "411"), (B, "20"), (C, "59"), (D, "22"), (E, "145"), (F, "44")]:
    s.circle(node[0], node[1], 6, "ink", None)
    s.text(node[0] - 9, node[1] - 7, num, "n", "end", "ink")
for n, x in LX.items():
    clone(x, LY, n, r=17)

# 4. GIAB anchors in the same block (sketch positions) -> which line is HP1 -----------------------------------
X4 = 0
for y, n, top, gt in [(335, 1, True, "1|0"), (445, 5, False, "0|1")]:
    clone(X4 + 24, y, n, r=18)
    two_lines(X4 + 50, X4 + 192, y, h=8)
    ly = y - 11 if top else y + 11
    for ax in (60, 80, 138, 156, 174, 190):
        s.circle(X4 + ax - 2, ly, 5.5, "hp1", "on", 1.5)
    s.star(X4 + 108, ly, 11, "mut")
    s.text(X4 + 218, y - 22, "6／6", "n", "middle", "hp1")
    s.arrow(X4 + 200, y + 2, X4 + 234, y + 2, c="ink2", sw=3, head=9)
    s.text(X4 + 242, y + 8, gt, "n", "start", "ink")
    s.text(X4 + 284, y + 8, "=", "n", "start", "ink")
    s.bar(X4 + 304, y + 2, 56, "hp1", 14)

# 5. after conversion: both clones put the SNV on HP1 --------------------------------------------------------------
X5 = XS[1]
for y, n in [(335, 1), (445, 5)]:
    clone(X5 + 34, y, n, r=22)
    two_lines(X5 + 70, X5 + 270, y, "hp1", "hp2", h=12)
    s.star(X5 + 170, y - 11, 12, "mut")
    s.text(X5 + 318, y + 10, "✓", "big", "middle", "stok")
s.text(X5 + 170, 399, "=", "big", "middle", "stok")

# 6. bar chart, one scale 0-100% ------------------------------------------------------------------------------
X6 = XS[2]
BX, BL = X6 + 24, 250
s.star(X6 + 34, 300, 12, "mut")
s.text(X6 + 54, 307, "3,232", "n", "start", "ink")
# top axis: 0 and 100% ticks, same scale for all three bars
s.line(BX, 338, BX + BL, 338, c="line2", sw=2)
for tx in (BX, BX + BL):
    s.line(tx, 332, tx, 344, c="line2", sw=2)
s.text(BX + BL, 329, "100%", "n", "middle", "mute")
s.text(BX, 329, "0", "n", "middle", "mute")
s.line(BX, 344, BX, 448, c="line2", sw=2)
bars = [(97.7, "c1", None, "轉換後"), (55.3, "unphased", None, "原始"), (6.6, "line", "line2", "隨機")]
for i, (pct, fill, edge, _) in enumerate(bars):
    y = 350 + i * 36
    s.rect(BX, y, BL * pct / 100, 24, fill, edge, r=3, sw=1.5)
    s.text(BX + BL * pct / 100 + 8, y + 19, f"{pct}%", "n", "start", "ink")
lx = X6 + 24
for pct, fill, edge, word in bars:
    s.rect(lx, 470, 18, 18, fill, edge, r=3, sw=1.5)
    s.text(lx + 24, 486, word, "s", "start", "ink2")
    lx += 24 + 18 * len(word) + 26

TITLE = "各株編號不同，轉成同一套座標後 97.7% 一致"
NOTES = ("這頁回答上週的疑問：八株的 HP 編號各自不同，97.7% 一致是怎麼比出來的。"
         "第一格是 8 株細胞。第二格：每一株是各自分相的，所以同一個 SNV，在 1 號株寫成 1|0，在 5 號株寫成 0|1，原始編號不能直接比。"
         "第三格是這 8 株排出來的參考樹，數字是每一枝的 SNV 數，最上面 7,969 個是 8 株共有的主幹 SNV。"
         "第四格是轉換：在同一個分相區塊裡，找其他主幹 SNV 當錨點，看它們的 GIAB 標籤；這個例子 6 個錨點全部同方向，"
         "所以 1 號株的 1|0、5 號株的 0|1，都對到 HP1。6 個錨點是真實數字，畫的位置是示意。"
         "第五格：轉完以後，兩株的這個 SNV 都在 HP1，一致。"
         "第六格是全部結果：3,232 個能比較的主幹 SNV，轉換後 97.7% 一致；直接比原始編號只有 55.3%；隨機是 6.6%。"
         "要注意，HP1、HP2 是 GIAB 組裝的編號，不是爸爸或媽媽那條。")

write_page("hp-flow", page("hp-flow", TITLE, s, notes=NOTES))
