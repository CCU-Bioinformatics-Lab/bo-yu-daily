"""Chapter "trunk": how long is the trunk? The share of truncal (clonal) SNVs in real tumours.

Added 2026-12-01. Same visual language as ch_a and ch_c: cells are circles, a mutation is a red star,
clones are green, purple and gold. Quotes and positions are in verify_ch_trunk.md; papers in src_ch_trunk.md.
Numbers marked 再分析 come from lab_report/sim_vs_real/ (this repo), not from the authors.
No simulator design here.
"""
import math
from lib import S

G, P, Y, K = "c1", "c2", "c3", "c4"


def node(s, x, y, fill, r=12):
    s.circle(x, y, r, fill, "cellline", 1.5)


def root(s, x, y, r=11):
    s.circle(x, y, r, "normal", "cellline", 1.5)


def stars_on(s, a, b, n, r=6.5, fill="mut", t0=.18, t1=.82):
    """n stars spread along the segment a-b."""
    for i in range(n):
        t = t0 + (t1 - t0) * (i + .5) / n if n > 1 else (t0 + t1) / 2
        s.star(a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, r, fill)


def edge(s, a, b, c, sw):
    s.line(a[0], a[1], b[0], b[1], c, sw)


def vtree(s, top, trunk_end, leaves, trunk_n, leaf_n, trunk_sw=6):
    """A tree drawn downward: root, trunk with stars, then one branch per leaf."""
    edge(s, top, trunk_end, G, trunk_sw)
    for (pt, c), n in zip(leaves, leaf_n):
        edge(s, trunk_end, pt, c, 4)
    stars_on(s, top, trunk_end, trunk_n, r=6, t0=.1, t1=.92)
    for (pt, c), n in zip(leaves, leaf_n):
        stars_on(s, trunk_end, pt, n, t0=.25, t1=.8)
    root(s, *top)
    node(s, *trunk_end, G)
    for pt, c in leaves:
        node(s, *pt, c)


# ---- 1. What the ratio is ----

def fig_define(bk):
    s = S("trunk-1", 800, 370)
    s.line(400, 16, 400, 300, "line", 1.5)
    s.text(200, 28, "主幹長", "h", "middle")
    s.text(600, 28, "主幹短", "h", "middle")
    vtree(s, (200, 56), (200, 196), [((120, 264), P), ((280, 264), Y)], 6, [2, 2])
    s.text(222, 112, "樹幹：每個癌細胞都有", "s")
    vtree(s, (600, 56), (600, 128), [((505, 262), P), ((600, 262), Y), ((695, 262), K)], 2, [3, 3, 2])
    s.text(622, 96, "樹幹", "s")
    for cx in (200, 600):
        s.text(cx, 292, "樹枝：只有部分細胞有", "s", "middle")
    s.text(200, 324, "樹幹 6 顆 ÷ 全部 10 顆 = 60%", "t", "middle")
    s.text(600, 324, "樹幹 2 顆 ÷ 全部 10 顆 = 20%", "t", "middle")
    s.text(400, 358, "truncal 比例 = 樹幹上的星 ÷ 全部的星（數字是示意）", "s", "middle")
    bk.fig(s, "truncal 比例：樹幹上的星占多少",
           "樹幹上的突變，每個癌細胞都有，叫 truncal（單一樣本裡常叫 clonal）。truncal 比例就是樹幹上的星除以全部的星。",
           "主幹長不等於腫瘤比較老。這個比例同時受兩件事影響：所有癌細胞的共同祖先（MRCA）出現得多晚，以及之後樹分了幾枝、各枝累積多少突變。",
           "TRACERx Renal 的作者舉了一個算術例子：如果兩個 subclone 在一半的分子時間分開，各自用和之前相同的速度累積突變，那主幹只占三分之一，兩個分枝各占三分之一。",
           None, ("T09",))


# ---- 2. Three ways to measure it ----

def tumor_color(a, b):
    if a > .3:
        return P
    if b > .45 and a < -.15:
        return Y
    return G


def fig_ways(bk):
    s = S("trunk-2", 800, 330)
    for x in (267, 533):
        s.line(x, 16, x, 290, "line", 1.5)
    heads = [(133, "單一樣本 bulk"), (400, "多區域 bulk"), (667, "單細胞")]
    for x, h in heads:
        s.text(x, 30, h, "h", "middle")
    # One sample.
    s.cluster(133, 125, 100, 56, tumor_color, 5)
    s.rect(52, 100, 50, 50, None, "ink", r=2, sw=2.5)
    s.lines(133, 210, ["只切一塊", "這一塊裡 CCF 約 100%", "→ 叫 clonal"], "s", "middle", 21)
    # Several regions.
    s.cluster(400, 125, 100, 56, tumor_color, 5)
    for bx, by in [(318, 100), (378, 76), (440, 104)]:
        s.rect(bx, by, 44, 44, None, "ink", r=2, sw=2.5)
    s.lines(400, 210, ["切好幾塊", "每一塊都 clonal", "→ 叫 truncal"], "s", "middle", 21)
    # Single cells.
    cells = [(605, 80, G, ["mut", "mut"]), (667, 80, P, ["mut", "mut", "star2"]), (729, 80, Y, ["mut", "mut", "star3"]),
             (605, 145, G, ["mut", "mut"]), (667, 145, P, ["mut", "mut", "star2"]), (729, 145, G, ["mut", "mut"])]
    for x, y, c, st in cells:
        s.cell(x, y, 23, c, st)
    s.lines(667, 210, ["一顆一顆定序", "每顆細胞都有", "→ 在樹幹上"], "s", "middle", 21)
    s.text(400, 300, "紅星：大家都有。深色星：只有部分細胞有。", "s", "middle")
    s.text(400, 322, "三種量法都叫 truncal，但「大家都有」的範圍不一樣", "t", "middle")
    bk.fig(s, "三種量法，三種 truncal",
           "「大家都有」要看是誰：單一樣本只看這一塊，多區域看每一塊，單細胞看每一顆定序到的細胞。",
           "不同量法得到的比例不能直接比大小。TRACERx 的作者特別說明：在某一區 clonal 的突變，不一定是 truncal。",
           "TRACERx421（肺癌，多區域 WES）：truncal 定義為每一區都 clonal 的突變。PCAWG（38 種癌，單一樣本 WGS）：subclonal 是只在部分細胞、在這個樣本所有癌細胞的 MRCA 之後才出現的突變；其他就是 clonal。",
           None, ("E3-11", "E2-04"))


# ---- 3. Multi-region cohorts ----

def htree(s, x0, y, L, f, colors=(P, Y, K), dy=20):
    """A tree drawn rightward. The trunk length is f of the whole length L."""
    tx = x0 + f * L
    s.line(x0, y, tx, y, G, 7)
    ends = [(x0 + L, y + (i - (len(colors) - 1) / 2) * dy) for i in range(len(colors))]
    for (ex, ey), c in zip(ends, colors):
        s.line(tx, y, ex, ey, c, 3)
    root(s, x0, y, 9)
    for (ex, ey), c in zip(ends, colors):
        s.circle(ex, ey, 6, c, "cellline", 1)
    s.circle(tx, y, 6, G, "cellline", 1)


def fig_multiregion(bk):
    s = S("trunk-3", 800, 380)
    x0, L = 300, 360
    s.text(20, 30, "多區域定序", "h")
    for f, lab in [(0, "0%"), (.5, "50%"), (1, "100%")]:
        s.line(x0 + f * L, 48, x0 + f * L, 340, "line", 1, dash=True)
        s.text(x0 + f * L, 42, lab, "n", "middle")
    rows = [
        ("肺癌（TRACERx）", "383 人，全部 SNV", .69, "69%", (.49, .83)),
        ("食道腺癌", "8 人，只算 non-silent", .44, "約 44%", None),
        ("腎透明細胞癌：原發灶", "TRACERx Renal，driver 事件", .32, "32%", None),
        ("腎透明細胞癌：轉移灶", "TRACERx Renal，driver 事件", .87, "87%", None),
    ]
    for i, (name, sub, f, val, band) in enumerate(rows):
        y = 96 + i * 72
        if band:
            s.rect(x0 + band[0] * L, y - 13, (band[1] - band[0]) * L, 26, "hl", r=3)
        htree(s, x0, y, L, f)
        s.text(20, y - 2, name, "b")
        s.text(20, y + 17, sub, "s")
        s.text(708, y + 5, val, "b")
    s.text(x0 + .66 * L, 96 + 30, "黃底：中間一半的病人", "s", "middle")
    s.text(400, 366, "綠色粗線（主幹）的長度 = truncal 比例（中位數）", "s", "middle")
    bk.fig(s, "多區域研究：主幹長短依癌別不同",
           "切好幾塊定序的研究裡，肺癌的主幹常比一半長；食道腺癌、腎癌原發灶的主幹較短。腎癌轉移灶的主幹又變長。",
           "四列的單位不同：肺癌算全部 SNV，食道腺癌只算改變蛋白質的突變，腎癌只算 driver 事件（突變加拷貝數改變）。只能看各自的高低，不能排成同一條尺。建樹研究的模擬常把 truncal 比例設成 0.5（CONIPHER 模擬工具的函式預設值），程式和論文都沒寫這個值的理由。",
           "肺癌：TRACERx 公開表 383 位病人，中位數 0.69，中間一半 0.49–0.83，最小 0.05、最大 1.00（再分析）。食道腺癌：8 位病人，non-silent 突變中位數 55.63% 不是每區都有（範圍 12.6%–69.4%），所以每區都有的約 44%。腎癌：轉移灶 clonal 比例 0.87，原發灶 0.32（已校正取樣區數），作者解讀為轉移經過瓶頸。",
           None, ("E3-11", "CONIPHER-SIM", "T08", "T02"))


# ---- 4. PCAWG ranges ----

PCAWG = [  # (name, n, p10, median, p90) from truncal_by_histology_nrpcc10.tsv
    ("毛細胞星狀細胞瘤", 67, .288, .431, .595),
    ("嫌色腎細胞癌", 45, .190, .461, .775),
    ("前列腺癌", 151, .257, .531, .739),
    ("慢性淋巴性白血病", 92, .409, .621, .843),
    ("乳癌", 121, .458, .700, .861),
    ("胰臟腺癌", 192, .441, .701, .862),
    ("大腸直腸癌", 47, .445, .747, .880),
    ("卵巢癌", 97, .528, .759, .900),
    ("肝癌", 176, .529, .799, .935),
    ("肺鱗狀細胞癌", 41, .678, .840, 1.0),
    ("黑色素瘤", 79, .661, .941, 1.0),
    ("全部 38 種", 1901, .370, .689, .898),
]


def fig_pcawg(bk):
    row = 25
    s = S("trunk-4", 800, 92 + len(PCAWG) * row + 40)
    x0, L = 300, 420
    s.text(400, 24, "PCAWG 單一樣本 WGS，每個腫瘤一個樣本（再分析）", "h", "middle")
    for f, lab in [(0, "0%"), (.5, "50%"), (1, "100%")]:
        s.line(x0 + f * L, 58, x0 + f * L, 70 + len(PCAWG) * row, "line", 1, dash=True)
        s.text(x0 + f * L, 52, lab, "n", "middle")
    for i, (name, n, p10, med, p90) in enumerate(PCAWG):
        y = 82 + i * row + (8 if i == len(PCAWG) - 1 else 0)
        last = i == len(PCAWG) - 1
        s.text(x0 - 12, y + 5, f"{name}（{n:,}）", "b" if last else "s", "end")
        s.rect(x0 + p10 * L, y - 5, (p90 - p10) * L, 10, "panel3" if not last else "ink2", r=5)
        s.circle(x0 + med * L, y, 5.5, "mut", "paper", 1.5)
        s.text(x0 + L + 14, y + 5, f"{med * 100:.0f}%", "n")
    if True:
        y = 82 + (len(PCAWG) - 1) * row
        s.line(30, y - 8, 770, y - 8, "line", 1)
    yb = 92 + len(PCAWG) * row + 18
    s.rect(70, yb - 9, 40, 10, "panel3", r=5)
    s.text(118, yb, "中間 80% 的腫瘤（P10–P90）", "s")
    s.circle(400, yb - 4, 5.5, "mut", "paper", 1.5)
    s.text(412, yb, "中位數；括號是腫瘤數", "s")
    bk.fig(s, "泛癌單樣本：38 種癌的 clonal 比例",
           "只定序一塊的 PCAWG 資料裡，clonal 比例中位數約七成，但癌別差很多：毛細胞星狀細胞瘤約四成，黑色素瘤超過九成。同一種癌裡，腫瘤之間也差很多。",
           "這是本 repo 用 PCAWG 公開表自己算的，數字和作者的論文對不上（例如肺鱗狀細胞癌：作者 subclonal 6.1%，再分析 16.3%），只能看高低順序。比例 = 100% 表示沒測到 subclone，不表示真的沒有。",
           "作者（Dentro 2021，校正漏抓的 SNV 後，平均 ± 標準差）：subclonal SNV 比例肺鱗狀細胞癌 6.1% ± 6.7%、頭頸鱗狀細胞癌 9.7% ± 11.9%、嫌色腎細胞癌 45.2% ± 22.7%、毛細胞星狀細胞瘤 61.3% ± 14.8%。作者也發現突變量、拷貝數改變、WGD、偵測力都解釋不了這個差異。TCGA 外顯子（約 6,000 例）：多數癌別 clonal 平均占 30%–60%。",
           None, ("E1-10", "T20"))


# ---- 5. The denominator ----

def fig_denominator(bk):
    s = S("trunk-5", 800, 400)
    top, tr = (200, 40), (200, 128)
    mids = [((120, 190), P), ((280, 190), Y)]
    leaves = [(70, 280, P), (120, 280, P), (170, 280, P), (230, 280, Y), (280, 280, Y), (330, 280, Y)]
    edge(s, top, tr, G, 6)
    for (pt, c) in mids:
        edge(s, tr, pt, c, 4)
    for x, y, c in leaves:
        m = mids[0][0] if c == P else mids[1][0]
        edge(s, m, (x, y), c, 2.5)
    stars_on(s, top, tr, 3)
    for (pt, c) in mids:
        stars_on(s, tr, pt, 1)
    root(s, *top)
    node(s, *tr, G)
    for pt, c in mids:
        node(s, *pt, c, 10)
    for x, y, c in leaves:
        s.circle(x, y, 21, c, "cellline", 1.5)
        for dx, dy in [(-6, -6), (6, -6), (-6, 6), (6, 6)]:
            s.star(x + dx, y + dy, 5.5)
    s.text(222, 78, "樹幹 3 顆", "s")
    s.text(36, 160, "中間分枝各 1 顆", "s")
    s.text(200, 326, "每顆細胞自己還有 4 顆（private）", "s", "middle")
    s.line(410, 16, 410, 340, "line", 1.5)
    rows = [("整棵樹", "3 ÷ 29 ≈ 10%", "小鼠黑色素瘤 23 株，long read：7.9%"),
            ("每顆細胞", "3 ÷ 8 ≈ 38%", "同一批，每株平均：62%"),
            ("bulk 看得到的", "3 ÷ 5 = 60%", "Burkitt 淋巴瘤 6 人：約 70%（再分析）")]
    for i, (h, calc, real) in enumerate(rows):
        y = 60 + i * 96
        s.text(432, y, h, "h")
        s.text(432, y + 26, calc + "（示意）", "t")
        s.text(432, y + 52, "真實：" + real, "s")
    s.text(400, 370, "同一棵樹，分母換一個，比例從 10% 變到 60%", "t", "middle")
    s.text(400, 392, "bulk 幾乎看不到每顆細胞自己的 private 突變", "s", "middle")
    bk.fig(s, "分母不同，比例差很多",
           "單細胞能看到每顆細胞自己的突變。把它們算進分母，主幹比例就變得很小；bulk 看不到它們，所以 bulk 的比例偏高。",
           "「單細胞量到的 truncal 比例比 bulk 低」主要是分母不同，不一定表示 bulk 錯。比較時要先寫清楚分母：整棵樹、每顆細胞，還是 bulk 看得到的。",
           "小鼠黑色素瘤 B2905（Nanopore long read，23 株單細胞衍生細胞株）：全部 SNV 中 7.89% 在樹幹，每株平均 62.23%。Burkitt 淋巴瘤（6 位兒童，正常與腫瘤 B 細胞共 250 顆單細胞 WGS）：bulk 抓到 98.4% 的樹幹突變、74.4% 的中間分枝突變、0.5% 的 private 突變；用作者的計數算，樹幹占全樹約 6%、占 bulk 看得到的約 70%（再分析）。轉移性大腸癌 tumoroid（6 位病人）：平均 56.0% 的突變是同一病人所有樣本共有。人類腫瘤用 long read 逐一報告 truncal 比例的研究，在已查來源內沒找到。",
           None, ("S02", "S23", "T42"))


# ---- 6. Illusion of clonality ----

def fig_illusion(bk):
    s = S("trunk-6", 800, 350)
    s.cluster(200, 150, 175, 92, lambda a, b: P if a < -.2 else G, 5.5)
    s.rect(62, 118, 64, 64, None, "ink", r=2, sw=2.5)
    s.rect(270, 118, 64, 64, None, "ink", r=2, sw=2.5)
    for bx, lab in [(94, "A 區"), (302, "B 區")]:
        s.rect(bx - 26, 92, 52, 24, "paper", "ink", r=4, sw=1.5)
        s.text(bx, 109, lab, "b", "middle")
    s.text(200, 270, "紫色 subclone 只長在左半邊", "s", "middle")
    s.line(410, 16, 410, 300, "line", 1.5)
    s.text(510, 30, "只定序 A 區", "h", "middle")
    s.text(690, 30, "A、B 都定序", "h", "middle")
    # Only A: the purple star sits on the trunk.
    a0, a1 = (510, 60), (510, 200)
    edge(s, a0, a1, G, 6)
    for t, f in [(.25, "mut"), (.5, "mut"), (.75, "star2")]:
        s.star(510, a0[1] + (a1[1] - a0[1]) * t, 7.5, f)
    root(s, *a0); node(s, *a1, P)
    s.text(510, 232, "樹幹 3 顆", "s", "middle")
    # A and B: the purple star moves to a branch.
    b0, b1, bp, bg = (690, 60), (690, 140), (640, 210), (740, 210)
    edge(s, b0, b1, G, 6); edge(s, b1, bp, P, 4); edge(s, b1, bg, G, 4)
    stars_on(s, b0, b1, 2, r=7.5)
    s.star(665, 175, 7.5, "star2")
    root(s, *b0); node(s, *b1, G); node(s, *bp, P); node(s, *bg, G)
    s.text(690, 242, "樹幹 2 顆", "s", "middle")
    s.text(600, 280, "深色星：只在紫色細胞的突變", "s", "middle")
    s.text(400, 322, "只看一塊，局部長滿的 subclone 會被算進樹幹", "t", "middle")
    bk.fig(s, "只看一塊，樹幹會被高估",
           "一個 subclone 如果剛好長滿你切的那一塊，它的突變在這塊裡人人都有，看起來就是 clonal。多切一塊，才發現別處沒有。這叫 illusion of clonality。",
           "多區域也不是真值：沒切到的地方仍可能藏著 subclone。取樣越多塊，找到的 subclone 越多（TRACERx 轉移灶，Pearson R = 0.6）。",
           "PCAWG 的 5 個多區域前列腺腫瘤：單一樣本分析平均漏掉 44% 的突變，26% 的 subclonal 突變看起來像 clonal。前列腺癌 pipeline 比較：單一區域判為 clonal 的 SNV，多區域後平均 66.6% ± 29.8% 仍是 clonal（平均 ± 標準差）。食道腺癌 8 人：除了 1 個腫瘤，每個都有 driver 突變出現這種現象。",
           "確定", ("E1-10", "T23", "T08", "T01", "T24"))


# ---- 7. Depth ----

def pile(s, x, y, n, marked, w=70, h=4, gap=1.6):
    site = x + w / 2
    s.line(site, y - 6, site, y + n * (h + gap) + 2, "line2", 1, dash=True)
    for i in range(n):
        yy = y + i * (h + gap)
        s.rect(x + (((i * 17) % 21) - 10) * .6, yy, w, h, "panel3", r=2)
        if i in marked:
            s.star(site, yy + h / 2, 4.5)


def fig_depth(bk):
    s = S("trunk-7", 800, 350)
    s.text(200, 26, "一個占 10% 細胞的 subclone", "h", "middle")
    s.text(200, 46, "它的突變只在約 5% 的 read 上（示意）", "s", "middle")
    s.text(95, 76, "depth 10", "b", "middle")
    pile(s, 60, 88, 10, set())
    s.text(95, 156, "0 條帶星", "s", "middle")
    s.text(95, 176, "→ 沒看到", "s", "middle")
    s.text(290, 76, "depth 40", "b", "middle")
    pile(s, 255, 88, 40, {11, 29})
    s.text(290, 322, "2 條帶星 → 看到了", "s", "middle")
    s.line(410, 16, 410, 300, "line", 1.5)
    s.text(510, 46, "淺定序", "h", "middle")
    s.text(690, 46, "深定序", "h", "middle")
    a0, a1 = (510, 80), (510, 210)
    edge(s, a0, a1, G, 6); stars_on(s, a0, a1, 3, r=7.5)
    root(s, *a0); node(s, *a1, G)
    s.text(510, 242, "只剩樹幹：100% clonal", "s", "middle")
    b0, b1, b2 = (690, 80), (690, 190), (730, 250)
    edge(s, b0, b1, G, 6); edge(s, b1, b2, P, 4)
    stars_on(s, b0, b1, 3, r=7.5); s.star(710, 220, 7.5, "star2")
    root(s, *b0); node(s, *b1, G); node(s, *b2, P, 9)
    s.text(690, 280, "多一個小分枝", "s", "middle")
    bk.fig(s, "測得淺，看起來更 clonal",
           "小 subclone 的突變只在少數 read 上。depth 不夠時一條都沒抽到，這個分枝就消失，剩下的看起來全在樹幹上。",
           "比例 = 100% 常表示「沒測到 subclone」。同一批資料去掉偵測力太低的樣本，100% 的樣本就少很多。",
           "depth 70 時，VAF 0.1 的突變偵測機率約 0.98，VAF 0.05 降到 0.69（TCGA 單樣本研究的估計）。PCAWG 公開表（再分析）：全部 2,658 個樣本中 23.3% 的 clonal 比例是 100%；只留偵測力夠的樣本（nrpcc ≥ 10，約等於二倍體、purity 50% 的 40×）後降到 4.9%。",
           "確定", ("T11", "E1-10"))


# ---- 8. Truncal ratio vs number of subclones ----

def fig_subclones(bk):
    s = S("trunk-8", 800, 360)
    s.text(400, 26, "PCAWG 單一樣本 WGS（再分析）：從樹根到葉都是 100%，主幹長 = clonal 比例中位數", "s", "middle")
    top, H = 58, 200
    groups = [(150, .748, 1, "1 個 subclone", "1,185"), (400, .533, 2, "2 個 subclone", "563"), (650, .359, 3, "3 個以上", "60")]
    for x, f, k, lab, n in groups:
        s.line(x - 95, top + H, x + 95, top + H, "line", 1, dash=True)
        t = (x, top + f * H)
        cols = [P, Y, K][:k]
        ends = [((x + (i - (k - 1) / 2) * 70, top + H), c) for i, c in enumerate(cols)]
        edge(s, (x, top), t, G, 7)
        for pt, c in ends:
            edge(s, t, pt, c, 4)
        root(s, x, top)
        node(s, *t, G, 10)
        for pt, c in ends:
            node(s, *pt, c, 10)
        s.text(x + 16, top + f * H / 2 + 5, f"{f * 100:.0f}%", "b")
        s.text(x, top + H + 34, lab, "b", "middle")
        s.text(x, top + H + 56, f"{n} 個腫瘤", "s", "middle")
    s.text(400, 346, "subclone 越多，主幹比例越低；另外三個資料集也一樣", "t", "middle")
    bk.fig(s, "subclone 越多，主幹比例越低",
           "在四個獨立的資料集裡，測到的 subclone 越多，truncal 比例越低。這個趨勢在控制偵測力、突變量、purity、癌別後仍在。",
           "每一組內的範圍很寬：PCAWG 有 1 個 subclone 的腫瘤，中間 80% 落在 46%–89%；2 個的落在 29%–78%。知道 subclone 數，只能粗略猜比例。這些相關全是本 repo 的再分析，原作者沒有做這個比較。",
           "PCAWG（單樣本 WGS，1,901 個）：中位數 75% → 53% → 36%。TCGA（單樣本 WES，5,056 個；clone 數含主幹那一群）：2 個 clone 75%、3 個 52%、5 個以上 12%，ρ = −0.57。TRACERx421（肺癌多區域，401 個）：0–2 個 subclone 94%、15 個以上 50%，ρ = −0.57，控制取樣區數後仍 −0.56。單細胞 panel（Miles 2020，血液腫瘤 111 個樣本，只有 driver）：ρ = −0.45。以上全是再分析。",
           None, ("E1-10", "T20", "E3-11", "S05"))


# ---- 9. Three causes ----

def fig_causes(bk):
    s = S("trunk-9", 800, 380)
    for x in (267, 533):
        s.line(x, 16, x, 320, "line", 1.5)
    s.text(133, 30, "生物：sweep", "h", "middle")
    s.text(400, 30, "算術", "h", "middle")
    s.text(667, 30, "重建方法", "h", "middle")
    # (a) one clone takes over.
    s.cluster(133, 100, 90, 46, lambda a, b: P if (a > .6 and b > .2) else G, 5)
    a0, a1, a2 = (133, 165), (133, 238), (178, 270)
    edge(s, a0, a1, G, 7); edge(s, a1, a2, P, 3)
    stars_on(s, a0, a1, 3, r=6)
    root(s, *a0, 9); node(s, *a1, G, 9); node(s, *a2, P, 7)
    s.lines(133, 298, ["一個 clone 取代其他", "→ 主幹長、subclone 少"], "s", "middle", 19)
    # (b) a new subclone brings its own stars.
    for cx, k, txt in [(340, 1, "4 ÷ 6 = 67%"), (465, 2, "4 ÷ 8 = 50%")]:
        t0, t1 = (cx, 62), (cx, 160)
        edge(s, t0, t1, G, 6)
        ends = [((cx + (i - (k - 1) / 2) * 50 + (25 if k == 1 else 0), 240), c) for i, c in enumerate([P, Y][:k])]
        for pt, c in ends:
            edge(s, t1, pt, c, 4)
        stars_on(s, t0, t1, 4, r=6)
        for pt, c in ends:
            stars_on(s, t1, pt, 2, r=6, t0=.3, t1=.75)
        root(s, *t0, 9); node(s, *t1, G, 9)
        for pt, c in ends:
            node(s, *pt, c, 8)
        s.text(cx, 266, txt, "s", "middle")
    s.lines(400, 298, ["主幹沒變短（示意）", "多一個 subclone 就多一批星"], "s", "middle", 19)
    # (c) the same CCF points cut two ways.
    pts = [(.98, 0), (1.0, 1), (.96, 2), (1.0, 3), (.85, 0), (.83, 1), (.87, 2), (.3, 0), (.28, 1)]
    for row, (y, groups) in enumerate([(100, [(.78, 1.04, G)]), (200, [(.92, 1.04, G), (.78, .91, Y)])]):
        x0, L = 570, 190
        s.line(x0, y + 22, x0 + L, y + 22, "line2", 1.5)
        s.text(x0, y + 40, "0", "n", "middle")
        s.text(x0 + L, y + 40, "CCF 1", "n", "middle")
        for lo, hi, c in groups + [(.22, .36, P)]:
            s.rect(x0 + lo * L, y - 20, (hi - lo) * L, 36, None, c, r=12, sw=2.5)
        for f, j in pts:
            s.circle(x0 + f * L, y - 8 + j * 6, 3.4, "mut")
    s.text(667, 72, "切法 1：2 群，clonal 多", "s", "middle")
    s.text(667, 172, "切法 2：3 群，clonal 少", "s", "middle")
    s.lines(667, 298, ["同一份資料", "兩個數字一起變"], "s", "middle", 19)
    s.text(400, 352, "三種來源都會讓兩者負相關；現有的觀測資料分不開", "t", "middle")
    bk.fig(s, "這個關係從哪裡來：三種可能",
           "subclone 多、主幹比例低，可能是生物（sweep 讓主幹長），可能是算術（每個 subclone 都帶自己的突變），也可能是建樹軟體切群的方式。",
           "不要讀成「truncal 比例決定 subclone 數」。三種來源都能各自產生這個相關，所以它不能證明因果。",
           "模型：driver 越強，一個 clone 越快取代其他，clonal 比例越大、腫瘤越單一。腎癌：轉移灶（經過瓶頸）clonal 比例 0.87，原發灶 0.32（driver 事件）。TRACERx421（再分析）：subclone 越多，clonal 突變的絕對數沒有變少（ρ = +0.13），比例下降幾乎全來自 subclonal 突變變多，符合算術效應。前列腺癌 293 個腫瘤、每個跑 20 條 pipeline（再分析）：同一個腫瘤只換 pipeline，clone 數和 clonal 比例的 ρ = −0.80，277 個腫瘤每一個都是負的。",
           "還不知道", ("T40", "T02", "E3-11", "T23"))


def build(bk):
    bk.chapter("trunk", "主幹有多長",
               "上一章每種癌症畫了一棵樹。這一章只看樹的一個部位：主幹。主幹上的突變，每個癌細胞都有。它占全部突變多少？答案依癌別、依量法、依分母而不同。")
    fig_define(bk)
    fig_ways(bk)
    fig_multiregion(bk)
    fig_pcawg(bk)
    fig_denominator(bk)
    fig_illusion(bk)
    fig_depth(bk)
    fig_subclones(bk)
    fig_causes(bk)
