"""Two chapters after ch_trunk: does a long trunk mean a straight tree, and why is a trunk long?

Added 2026-12-01. Same visual language as ch_a and ch_c: cells are circles, a mutation is a red star,
clones are green, purple and gold; trees run top-down from a grey normal cell.
Numbers marked 再分析 come from lab_report/sim_vs_real/2026-11-30_* result files; see verify_ch_shape.md.
No HG008, no simulator design.
"""
from lib import S


# ---------- small drawing helpers ----------

def node(s, x, y, fill="c1", r=12, dash=False):
    if dash:
        s.circle(x, y, r, "panel2", "ink2", 1.5, dash=True)
    else:
        s.circle(x, y, r, fill, "cellline", 1.5)


def root(s, x, y):
    s.cell(x, y, 10, "normal")


def stars_on(s, a, b, n, r=6, fill="mut", pad=.18):
    """n stars evenly along the edge a-b."""
    for i in range(n):
        t = pad + (1 - 2 * pad) * (i + .5) / n
        s.star(a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, r, fill)


def edge(s, a, b, c="line2", sw=2.5, dash=False):
    s.line(a[0], a[1], b[0], b[1], c, sw, dash)


def icon(s, x, y, kind, k=1.0):
    """A tiny clone tree: linear chain, star, or mixed. (x, y) is the root."""
    c = {"linear": "c2", "star": "c1", "fork": "c1", "mixed": "ink2"}[kind]
    if kind == "linear":
        pts = [(x, y), (x, y + 12 * k), (x, y + 24 * k)]
        edge(s, pts[0], pts[1], c, 1.6); edge(s, pts[1], pts[2], c, 1.6)
    elif kind == "fork":
        pts = [(x, y), (x - 9 * k, y + 22 * k), (x + 9 * k, y + 22 * k)]
        for p in pts[1:]:
            edge(s, pts[0], p, c, 1.6)
    elif kind == "star":
        pts = [(x, y), (x - 9 * k, y + 20 * k), (x, y + 22 * k), (x + 9 * k, y + 20 * k)]
        for p in pts[1:]:
            edge(s, pts[0], p, c, 1.6)
    else:
        pts = [(x, y), (x - 6 * k, y + 12 * k), (x - 6 * k, y + 24 * k), (x + 7 * k, y + 14 * k)]
        edge(s, pts[0], pts[1], c, 1.6); edge(s, pts[1], pts[2], c, 1.6); edge(s, pts[0], pts[3], c, 1.6)
    for p in pts:
        s.circle(p[0], p[1], 3.6 * k, c)


def ultra(s, x0, w, ytop, ybot, tree, color="c2"):
    """A time-scaled tree. tree = (t, [kids]) with t in 0..1 from top to bottom; a leaf is None.
    Leaves sit at the bottom (the sampling time); x spreads leaves evenly over [x0, x0 + w]."""
    leaves = []
    def count(n):
        if n is None:
            leaves.append(1); return
        for k in n[1]:
            count(k)
    count(tree)
    step = w / max(len(leaves) - 1, 1)
    pos = [0]
    Y = lambda t: ytop + (ybot - ytop) * t
    def draw(n):
        if n is None:
            x = x0 + pos[0] * step; pos[0] += 1
            return x, ybot
        t, kids = n
        xs = [draw(k) for k in kids]
        y = Y(t)
        for kx, ky in xs:
            s.line(kx, y, kx, ky, color, 2.2)
        s.line(min(k[0] for k in xs), y, max(k[0] for k in xs), y, color, 2.2)
        return sum(k[0] for k in xs) / len(xs), y
    return draw(tree)


# ---------- chapter 1: trunk length and tree shape ----------

def shape(bk):
    bk.chapter("shape", "主幹長，樹就比較直嗎？",
               "上一章看了主幹有多長、各種癌症差多少。這一章問下一步：主幹長的腫瘤，樹是一條直線，還是分出很多枝？"
               "先看理論怎麼想，再看單細胞和一大群腫瘤的資料怎麼說。")

    # 1. Four modes, four trunks.
    s = S("shape-1", 800, 400)
    s.text(400, 26, "上面是正常細胞，粗線是主幹，往下是主幹之後的分枝", "h", "middle")
    cols = [(100, "Linear 直線"), (300, "Branching 分枝"), (500, "Neutral 中性"), (700, "Punctuated 爆發")]
    for x, name in cols:
        s.text(x, 62, name, "h", "middle")
        root(s, x, 92)
    # Linear: every sweep folds the old clone into the trunk.
    x = 100
    edge(s, (x, 102), (x, 150), "c1", 6); edge(s, (x, 150), (x, 200), "c1", 6); edge(s, (x, 200), (x, 240), "c1", 6)
    node(s, x, 150, r=8, dash=True); node(s, x, 200, r=8, dash=True)
    s.cell(x, 252, 16, "c3", ["mut"])
    s.text(x + 16, 154, "中間型（少見）", "s"); s.text(x + 16, 204, "中間型（少見）", "s")
    # Branching: trunk can be short or long.
    x = 300
    edge(s, (x, 102), (x, 150), "c1", 6, dash=True)
    s.text(x - 10, 132, "可短", "s", "end"); s.text(x - 10, 150, "可長", "s", "end")
    node(s, x, 158, "c1", 11)
    for cx, cy, col in [(255, 220, "c2"), (345, 214, "c3")]:
        edge(s, (x, 168), (cx, cy), "line2", 3); node(s, cx, cy, col, 12)
    edge(s, (255, 232), (235, 262), "line2", 2.5); node(s, 235, 268, "c2", 9)
    edge(s, (345, 226), (365, 258), "line2", 2.5); node(s, 365, 264, "c3", 9)
    # Neutral: many small branches; the trunk length is not described.
    x = 500
    edge(s, (x, 102), (x, 150), "c1", 6, dash=True)
    node(s, x, 156, "c1", 9)
    for dx in (-60, -40, -20, 0, 20, 40, 60):
        end = (x + dx, 214 + abs(dx) * .3)
        edge(s, (x, 164), end, "line2", 1.6)
        s.circle(end[0], end[1], 4.5, "c2" if dx % 40 else "c3")
        for ddx in (-7, 7):
            edge(s, end, (end[0] + ddx, end[1] + 30), "line2", 1.2)
            s.circle(end[0] + ddx, end[1] + 30, 3, "c4")
    # Punctuated: a long root, then a burst that stays.
    x = 700
    edge(s, (x, 102), (x, 205), "c1", 6)
    node(s, x, 210, "c1", 9)
    for cx, col in [(655, "c2"), (700, "c3"), (745, "c4")]:
        edge(s, (x, 218), (cx, 250), "line2", 3); node(s, cx, 258, col, 13)
    rows = [("主幹：每次 sweep 都併入", "之後：幾乎只剩一群"), ("主幹：可短可長", "之後：幾群同時長大"),
            ("主幹：原文沒有說", "之後：很多小枝，沒有贏家"), ("主幹：很長的 root", "之後：早期爆發，再穩定")]
    for (x, _), (a, b) in zip(cols, rows):
        s.text(x, 310, a, "s", "middle"); s.text(x, 332, b, "s", "middle")
    s.text(400, 376, "虛線：原文沒說主幹多長。四種是典型圖樣，真實腫瘤常混合，也會隨時間改變。", "s", "middle")
    bk.fig(s, "四種模式，各留下什麼主幹", "四種模式主要在說主幹之後發生什麼。只有直線型把主幹一直拉長；分枝型的主幹可短可長；中性型沒有規定主幹長短；爆發型是一段長主幹接幾群一起長大。",
           "「中性」不等於主幹短。中性描述的是主幹之後沒有贏家，主幹本身由第一顆癌細胞出現前的歷史決定。例如晚期大腸癌常被說是中性，但 driver 多在主幹上。",
           "綜述 Davis 2017 的定義：直線型「a major dominant clone, with only rare intermediates」；分枝型有的「short trunks and many branches」，有的「very long trunks and few branches」，乳癌和腎癌兩種都有；爆發型是「a long root node and one or a few dominant clones」。Big Bang 模型的作者認為分枝樹自然由早期爆發產生。",
           "還在爭論", ("T65", "E1-03", "T60"))

    # 2. A sweep turns branches into trunk.
    s = S("shape-2", 800, 350)
    s.text(200, 26, "Sweep 之前", "h", "middle")
    s.text(600, 26, "B 取代其他 clone 之後", "h", "middle")
    r, a, b, c = (200, 62), (200, 150), (140, 250), (260, 250)
    root(s, *r); edge(s, (200, 72), a, "c1", 5); stars_on(s, (200, 72), a, 4, pad=.08)
    edge(s, a, b, "line2", 3); stars_on(s, a, b, 3); edge(s, a, c, "line2", 3); stars_on(s, a, c, 2)
    node(s, *a, "c1", 13); node(s, *b, "c2", 15); node(s, *c, "c3", 15)
    s.text(b[0], b[1] + 6, "B", "b", "middle", "on"); s.text(c[0], c[1] + 6, "C", "b", "middle", "on")
    s.text(200, 296, "主幹 4 個，樹枝 5 個", "b", "middle")
    s.text(200, 318, "主幹比例 4／9", "s", "middle")
    s.arrow(330, 160, 450, 160, sw=3)
    s.text(390, 142, "B 長得比較好", "s", "middle")
    r, a, b, c = (600, 62), (600, 130), (600, 205), (690, 205)
    root(s, *r); edge(s, (600, 72), a, "c1", 5); stars_on(s, (600, 72), a, 4, pad=.08)
    edge(s, a, b, "c1", 5); stars_on(s, a, b, 3, pad=.22)
    edge(s, a, c, "line2", 2, dash=True); s.circle(c[0], c[1], 12, "panel2", "ink2", 1.2, dash=True); s.xmark(*c, 8, "mut", 2.5)
    s.text(c[0] + 18, c[1] + 5, "C 消失", "s")
    node(s, *a, "c1", 9); node(s, *b, "c2", 13)
    for dx in (-40, 40):
        e = (600 + dx, 262)
        edge(s, (600, 218), e, "line2", 2.5); stars_on(s, (600, 218), e, 1, 5, pad=.3); node(s, *e, "c2", 10)
    s.text(600, 296, "主幹 7 個，樹枝 2 個", "b", "middle")
    s.text(600, 318, "主幹比例 7／9", "s", "middle")
    s.text(400, 344, "星星數是教學用的數字。B 的突變原本是樹枝，sweep 之後每顆癌細胞都有，變成主幹。", "s", "middle")
    bk.fig(s, "Sweep 把樹枝變成主幹", "一群細胞取代其他細胞時，它身上原本只有部分細胞有的突變，變成人人都有。主幹變長，樹也變得比較直。這是「主幹長、樹就直」最常被提出的理由。",
           "支持這個連動的證據多在 driver 層級：clone 用 driver 定義時，clonal driver 多的腫瘤 clone 少，有一部分是定義造成的。全部 SNV 的主幹比例和樹形有沒有一起變，這幾篇都沒有直接量。",
           "Wilms 瘤論文：一路「iterative driver mutations and clonal sweeps」的癌症，預期有長主幹和大 subclone。腎癌多區域（TRACERx Renal，101 人）：多個 clonal driver 的腫瘤 clone 較少（平均 5 個）、ITH 低。Niida 2020 模型：driver 強時走「linear-replacing」，clonal 突變比例大。Noble 2022 模型：連續 sweep 產生近似直線的 driver 樹。都是 short read 或模型。",
           "還在爭論", ("T41", "E1-05", "T40", "E1-07"))

    # 3. Models: the trunk is set before the first cancer cell, the shape after.
    s = S("shape-3", 800, 360)
    s.text(400, 26, "同一段主幹，接上兩種長法（模型）", "h", "middle")
    for x, title, sub in [(220, "長得快", "死亡／出生 δ = 0.72"), (580, "長得慢", "死亡／出生 δ = 0.99")]:
        s.text(x, 60, title, "h", "middle"); s.text(x, 80, sub, "s", "middle")
        root(s, x, 104)
        edge(s, (x, 114), (x, 190), "c1", 5); stars_on(s, (x, 114), (x, 190), 4, pad=.08)
        node(s, x, 196, "c1", 11)
    s.text(276, 156, "第一顆癌細胞", "s"); s.text(276, 174, "已帶的突變", "s")
    s.text(636, 156, "第一顆癌細胞", "s"); s.text(636, 174, "已帶的突變", "s")
    for dx, col in [(-60, "c2"), (-20, "c3"), (20, "c4"), (60, "c2")]:
        edge(s, (220, 206), (220 + dx, 262), "line2", 2.5); node(s, 220 + dx, 268, col, 10)
    s.text(220, 306, "星狀樹", "b", "middle")
    prev = (580, 206)
    for y, col in [(236, "c2"), (264, "c3"), (292, "c4")]:
        edge(s, prev, (580, y - 9), "line2", 2.5); node(s, 580, y, col, 9); prev = (580, y + 9)
    s.text(625, 268, "直線樹", "b")
    s.line(400, 50, 400, 320, "line", 1.5, True)
    s.text(400, 346, "主幹長度兩邊相同；不同的是起始後的生長。圖中只畫最早幾個存活的突變。", "s", "middle")
    bk.fig(s, "模型：主幹和樹形由不同的事決定", "在中性生長模型裡，第一顆癌細胞出生前累積的突變，全部變成主幹。主幹之後的樹形，看的是起始後細胞長多快、死多少。所以主幹一樣長，樹形可以完全不同。",
           "這些模型沒有 driver，也沒有空間結構。加進強的 driver，sweep 會同時改變主幹和樹形（見前一張）。模型說的是「可以分開」，不是「一定分開」。",
           "Williams 2016：第一顆癌細胞已帶的突變「will be borne by every cell」，模型只描述之後的 subclonal 突變。Bozic 2016：δ = 0.72 時最可能的樹是星狀，δ = 0.99 時是直線。Niida 2020：driver 和突變率都高時，「linear-replacing」和「neutral-branching」會同時發生，所以主幹比例高不對應單一種樹形。",
           "還在爭論", ("E1-01", "T80", "T40"))

    # 4. Single-cell colonies: same trunk share, different shape (MPN).
    s = S("shape-4", 800, 400)
    s.text(400, 26, "MPN 病人的造血 colony 樹：只畫帶 driver 的那一支，越往下越晚", "h", "middle")
    panels = [(60, "PD7271（24 歲取樣）", 24, 2.3, .09, "72%",
               (.096, [(.13, [(.16, [None, None]), (.19, [None, (.23, [None, None])])]), (.27, [None, (.62, [None, None])])])),
              (440, "PD6634（60 歲取樣）", 60.3, 6.1, .10, "3%",
               (.10, [(.41, [(.66, [None, None]), (.80, [None, None])]), (.26, [(.55, [None, (.91, [None, None])]), None])]))]
    top, bot = 84, 300
    for x0, title, age, mrca, frac, coal, tree in panels:
        s.text(x0 + 150, 58, title, "h", "middle")
        ym = top + (bot - top) * mrca / age
        y5 = top + (bot - top) * min(mrca + 5, age) / age
        s.rect(x0 + 10, ym, 280, y5 - ym, "hl", r=2)
        rx, _ = ultra(s, x0 + 45, 210, top, bot, tree, "c2")
        s.line(rx, top, rx, ym, "c1", 5)
        s.circle(rx, top, 6, "normal", "cellline", 1)
        s.text(x0 + 150, 326, f"主幹比例 {frac:.2f}", "b", "middle")
        s.text(x0 + 150, 348, f"MRCA 後 5 年內的分岔：{coal}", "s", "middle")
    s.text(40, top + 4, "受孕", "s", "end"); s.text(40, bot + 4, "取樣", "s", "end")
    s.text(400, 384, "黃色帶：MRCA 之後 5 年。樹形是示意，依兩個再分析數字畫；colony 數不是實際數量。", "s", "middle")
    bk.fig(s, "單細胞：主幹差不多，樹形不同", "兩位 MPN 病人的主幹都只占約一成。左邊在 MRCA 後很快分成很多枝（爆發）；右邊的分岔散在幾十年裡（慢慢擴張）。主幹比例一樣，樹形卻不同。",
           "這裡的主幹比例是用時間換算的近似值（MRCA 年齡 ÷ 取樣年齡），爆發指標也是本 repo 自己定的，不是作者的分類。",
           "再分析 Williams 2022 公開的時間樹（12 位病人，1,013 個 colony，short read WGS），排除 1 位後 n = 11：主幹比例和「5 年內分岔比例」的 Spearman ρ = 0.28，看不出關係。作者原文也說 PD6634 是「slow expansion」，PD7271 是「more rapid historical expansion」。另一篇 CML（Kamizela 2025）的樹形都是長主幹加爆發，結果檔 7 位的主幹比例在 0.71–0.88。都是血液腫瘤。",
           "還在爭論", ("S21", "S22"))

    # 5. Sometimes both move together: Wilms tumour.
    s = S("shape-5", 800, 340)
    s.text(200, 26, "嬰兒的低突變 Wilms 瘤", "h", "middle")
    s.text(600, 26, "突變較多的 Wilms 瘤", "h", "middle")
    root(s, 200, 62); edge(s, (200, 72), (200, 96), "c1", 5); node(s, 200, 100, "c1", 7)
    s.text(214, 92, "共有 9–26 個", "s")
    for dx in (-120, -72, -24, 24, 72, 120):
        edge(s, (200, 106), (200 + dx, 250), "line2", 2.2); node(s, 200 + dx, 256, "c2" if dx < 0 else "c3", 8)
    s.text(200, 290, "每支 private 數百個", "b", "middle")
    s.text(200, 312, "梳子狀：主幹極短、樹枝很長", "s", "middle")
    root(s, 600, 62); edge(s, (600, 72), (600, 196), "c1", 6); stars_on(s, (600, 72), (600, 196), 5)
    node(s, 600, 202, "c1", 11); s.text(616, 140, "主幹長很多", "s")
    edge(s, (600, 212), (560, 252), "line2", 3); node(s, 560, 258, "c2", 16)
    edge(s, (600, 212), (650, 244), "line2", 2); node(s, 650, 248, "c3", 7)
    s.text(530, 262, "大 subclone", "s", "end")
    s.text(600, 290, "長主幹加大 subclone", "b", "middle")
    s.text(600, 312, "右圖的長度原文這段沒給數字", "s", "middle")
    s.line(400, 44, 400, 320, "line", 1.5, True)
    bk.fig(s, "有時兩者一起變：Wilms 瘤", "在 Wilms 瘤裡，樹形不同的腫瘤，主幹長度也差很多。作者認為兩者由同一件事決定：需要幾個 driver、要不要經過 sweep。",
           "這個例子只有幾個腫瘤，沒有統計檢定。它說明兩者「可以一起變」，不是「一定一起變」。",
           "Lee-Six 2025（organoid 和顯微切割，101 個基因組）：低突變腫瘤「an extremely short trunk of 9–26 shared mutations, followed by private branches hundreds of mutations long」；突變較多的「far longer trunks and large subclones」。作者模型：一個 driver 就夠時長成梳子狀；需要多個 driver、每個都 sweep 時，主幹被拉長。兒童治療後骨髓腫瘤（Bertrums 2024）也類似：TP53 正常的主幹長、樹枝短；TP53 缺失的主幹突變少、樹枝有數百個，每組只有 1–3 位病人。",
           "還在爭論", ("T41", "S24"))

    # 6. Bulk cohorts: every truncal tertile has every shape.
    s = S("shape-6", 800, 360)
    s.text(400, 26, "TCGA 單一樣本、3 個以上 clone：一個圖示約代表 5% 的腫瘤", "h", "middle")
    rows_ = [("主幹比例低", "0.00–0.15，809 個", (1, 9, 10)), ("主幹比例中", "0.15–0.53，810 個", (1, 8, 11)),
             ("主幹比例高", "0.53–1.00，810 個", (1, 5, 14))]
    for i, (name, sub, (nl, nm, ns)) in enumerate(rows_):
        y = 70 + i * 82
        s.text(30, y + 14, name, "b"); s.text(30, y + 34, sub, "s")
        kinds = ["linear"] * nl + ["mixed"] * nm + ["star"] * ns
        for j, k in enumerate(kinds):
            icon(s, 236 + j * 27, y, k, .82)
    for x, k, label in [(250, "linear", "直線"), (390, "mixed", "混合"), (530, "star", "星狀")]:
        icon(s, x, 300, k)
        s.text(x + 18, 318, label, "s")
    s.text(400, 352, "四捨五入到 20 格。直線三列都約 6%；星狀在高的那列多一些。", "s", "middle")
    bk.fig(s, "一大群腫瘤：每一段主幹比例，三種樹都有", "把腫瘤依主幹比例分成低、中、高三段。每一段都同時有直線、混合、星狀的樹。主幹比例不能決定樹形。",
           "固定 clone 數後，TCGA 的分枝樹主幹比例反而略高，方向和「sweep 讓主幹長、樹變直」相反，效應也小。樹是單一樣本重建的，方法本身可能造成這個差異。",
           "再分析（本 repo）：TCGA（Raynaud 2018 公開表，WES，PhyloWGS）19 個癌別合併，同癌別、同 clone 數內比，分枝樹的主幹比例排名比直線樹高 0.105（p = 0.0005）。TRACERx421 肺癌多區域（Frankell 2023，CONIPHER）：三段各 129 個腫瘤，直線 0／4／6 個，其餘是混合或星狀；LUAD 和 LUSC 方向不一致（−0.21，p = 0.30；+0.07，p = 0.64）。都是 short read 重建的樹，不是真值。",
           "還在爭論", ("T20", "E3-11"))

    # 7. Three-clone trees: how often linear depends on how you measure.
    s = S("shape-7", 800, 350)
    s.text(400, 26, "只看 3 個 clone 的樹：直線占多少？一個圖示約 10%", "h", "middle")
    groups = [(140, "TCGA", "單一 bulk 樣本", "122／1,125 = 11%", 1),
              (400, "TRACERx 肺癌", "多區域 bulk", "5／18 = 28%", 3),
              (660, "AML 單細胞", "只看 driver 基因", "18／19 = 95%", 9)]
    for x, name, sub, frac, nl in groups:
        s.text(x, 64, name, "h", "middle"); s.text(x, 84, sub, "s", "middle")
        for j in range(10):
            icon(s, x - 88 + (j % 5) * 44, 110 + (j // 5) * 56, "linear" if j < nl else "fork", 1.25)
        s.text(x, 248, frac, "b", "middle")
    s.text(400, 292, "紫：直線 A → B → C　　綠：分枝 A → B、A → C", "s", "middle")
    s.text(400, 322, "同一個問題，答案從 11% 到 95%，看資料是什麼、樹怎麼建。", "s", "middle")
    bk.fig(s, "同一個問題，不同資料給不同答案", "問「3 個 clone 的樹多常是直線」，bulk 單一樣本說約一成，多區域說約三成，單細胞 driver panel 說幾乎全部。差別主要來自資料和建樹方法，不一定是腫瘤本身。",
           "三份資料的「clone」意思不同：TCGA 和 TRACERx 是一群 SNV；AML 單細胞是一個 driver 基因。數字不能直接比大小，只能說答案很依賴量法。",
           "再分析（本 repo）：TCGA 用 Raynaud 2018 的 PhyloWGS 樹；TRACERx421 用 CONIPHER 樹；AML 用 Morita 2020 的 SCITE 單細胞突變樹（123 位病人，保留 56 棵）。另一種量法（PCAWG，Dentro 2021，用 read 上的 SNV 對）：兩個 subclone 是兄弟的機率是親子的 3.11 倍。都是 short read 或 panel 單細胞。",
           "還在爭論", ("T20", "E3-11", "E1-14", "E3-13"))

    # 8. A correlation built into the arithmetic.
    s = S("shape-8", 800, 350)
    s.text(400, 26, "規則：bulk VAF ≥ 最大 VAF 的一半，就算 truncal", "h", "middle")
    def bars(x0, items, title, verdict):
        s.text(x0 + 160, 64, title, "h", "middle")
        for i, (lab, v, col) in enumerate(items):
            y = 96 + i * 46
            s.text(x0 + 10, y + 15, lab, "b")
            s.rect(x0 + 40, y, 260, 22, "panel", r=3)
            s.rect(x0 + 40, y, 260 * v, 22, col, r=3)
            s.text(x0 + 308, y + 16, f"{v:.0%}", "s")
        s.line(x0 + 170, 86, x0 + 170, 236, "mut", 2, dash=True)
        s.text(x0 + 170, 256, "一半", "s", "middle")
        s.text(x0 + 160, 290, verdict, "b", "middle")
    bars(30, [("A", 1, "c1"), ("B", .8, "c2"), ("C", .6, "c3")], "直線：A → B → C", "三個都過線：truncal = 3／3")
    bars(430, [("A", 1, "c1"), ("B", .6, "c2"), ("C", .4, "c3")], "分枝：A → B，A → C", "只有 B 過線：truncal = 2／3")
    s.text(400, 336, "兄弟 B 和 C 加起來不能超過 A，所以分枝樹最多只有一個兄弟過線。比例是示意。", "s", "middle")
    bk.fig(s, "小心：有的相關是算出來的", "AML 單細胞資料裡，主幹比例越高，直線樹越多。但這有一大部分是規則造成的：兩個兄弟 clone 的比例加起來不能超過父母，所以分枝樹的主幹比例天生有上限。",
           "看到「直線樹的主幹比例比較高」時，先檢查樹形和主幹比例是不是用同一份資料、同一條規則算出來。是的話，相關可能只是算術。",
           "再分析（本 repo，Morita 2020）：3 個以上 clone 時，主幹比例低、中、高三段的直線比例是 13%（2／15）、55%（11／20）、91%（19／21）；固定 clone 數後，非直線樹的主幹比例排名低 0.335（p = 0.001）。主幹比例來自同一位病人的 bulk VAF，樹來自單細胞，只有 driver 基因。",
           "還在爭論", ("E1-14", "E3-13"))

    # 9. Where you sample changes the tree you see.
    s = S("shape-9", 800, 360)
    s.text(200, 26, "在同一塊裡取三個樣本", "h", "middle")
    s.text(600, 26, "跨三塊各取一個樣本", "h", "middle")
    col = lambda a, b: "c1" if a < -.33 else ("c2" if a < .33 else "c3")
    for cx, picks in [(200, [(200, 82), (182, 118), (218, 150)]), (600, [(540, 116), (600, 116), (660, 116)])]:
        s.cluster(cx, 116, 110, 56, col, r=5.5)
        for px, py in picks:
            s.rect(px - 9, py - 9, 18, 18, None, "ink", r=2, sw=2.5)
    root(s, 200, 200); edge(s, (200, 210), (200, 238), "c1", 5); node(s, 200, 242, "c1", 8)
    edge(s, (200, 250), (200, 272), "line2", 2.5); node(s, 200, 278, "c2", 8)
    edge(s, (200, 286), (200, 304), "line2", 2.5); node(s, 200, 308, "c2", 8)
    s.text(224, 282, "看起來像直線或中性", "s")
    root(s, 600, 200); edge(s, (600, 210), (600, 238), "c1", 5); node(s, 600, 242, "c1", 8)
    for dx, c in [(-60, "c1"), (0, "c2"), (60, "c3")]:
        edge(s, (600, 250), (600 + dx, 296), "line2", 2.5); node(s, 600 + dx, 302, c, 9)
    s.text(680, 270, "看起來像分枝", "s")
    s.line(400, 44, 400, 330, "line", 1.5, True)
    s.text(400, 350, "黑框：取樣位置。三種顏色：腫瘤裡的三塊區域。", "s", "middle")
    bk.fig(s, "取樣位置也會改變看到的樹", "同一顆腫瘤，在同一塊裡取樣，樹看起來像直線或中性；跨不同區塊取樣，樹看起來像分枝。所以文獻裡的「演化模式」，有一部分取決於取了哪裡。",
           "這是作者用來說明偏差的想像例子，不是逐一量出來的比例。只有一塊 bulk 樣本時，樹形本身也常有好幾個解。",
           "Liu 2024（13 個肝癌、235 個區域）：取樣太少會有「blind man and an elephant」偏差，在區塊內取樣像 linear 和 neutral，跨區塊像 branched。Qi 2019：TRACERx 100 位肺癌病人，bulk 建樹中位數每人有 3 個同樣合理的解，樣本越少解越多。",
           "還在爭論", ("T67", "T81"))


# ---------- chapter 2: why is a trunk long? time vs speed ----------

def why(bk):
    bk.chapter("trunkwhy", "主幹長，是活得久還是突變變快？",
               "上一章看到主幹長短和樹形大多分開決定。那主幹本身為什麼長？這一章只看時間和突變速度。"
               "突變時鐘本身在圖 {speed:2} 和圖 {mtime:7} 講過，這裡只問：它們怎麼改變主幹占的比例。")

    # 1. A constant rate cancels out.
    s = S("trunkwhy-1", 800, 350)
    s.text(400, 26, "同一段歷史，突變速度不同", "h", "middle")
    for x, title, k in [(200, "速度 × 1", 1), (600, "速度 × 2（一路都快）", 2)]:
        s.text(x, 60, title, "h", "middle")
        root(s, x, 88)
        a = (x, 190)
        edge(s, (x, 98), a, "c1", 5)
        stars_on(s, (x, 98), a, 3 * k, 5.5, pad=.08)
        node(s, *a, "c1", 11)
        for dx, col in [(-70, "c2"), (70, "c3")]:
            e = (x + dx, 268)
            edge(s, (x, 200), e, "line2", 3); stars_on(s, (x, 200), e, k, 5.5, pad=.2); node(s, *e, col, 12)
        s.text(x, 306, f"主幹 {3 * k} 個，樹枝 {2 * k} 個 → {3 * k}／{5 * k} = 0.6", "b", "middle")
    s.line(400, 44, 400, 320, "line", 1.5, True)
    s.text(400, 340, "速度同時乘在主幹和樹枝上，相除後就抵消。星星數是教學用的數字。", "s", "middle")
    bk.fig(s, "速度一路不變時，速度不改變比例", "突變速度加倍，主幹和樹枝的突變一起加倍，比例不變。所以只要速度從頭到尾一樣，決定主幹比例的是時間：主幹那段經過多久，之後又長了多久。",
           "這是算術推論，論文沒有直接寫。真實腫瘤的速度不一定固定，下兩張圖看速度改變時會怎樣。",
           "腎細胞癌（ccRCC，Mitchell 2018）：突變量和年齡成直線，每年約 87 個；加進年齡平方項也沒有改善，和固定速度相容。只有這一個癌別，是跨病人的相關。第一步發生在幾十年前的例子見圖 {mtime:8}。",
           "還在爭論", ("E3-04",))

    # 2. A long life before the first cancer cell makes a long trunk.
    s = S("trunkwhy-2", 800, 380)
    s.text(400, 26, "CLL 的例子：61 歲診斷，假設 54 歲時第一個 driver 出現", "h", "middle")
    s.arrow(60, 140, 750, 140, c="line2", sw=2)
    for x, age, n in [(90, "出生", 0), (250, "20 歲", 2), (410, "40 歲", 4), (560, "54 歲", 5)]:
        s.cell(x, 100, 22, "normal", ["mut"] * n if n < 4 else [])
        if n >= 4:
            for k in range(n):
                s.star(x - 12 + (k % 3) * 12, 94 + (k // 3) * 12, 5)
        s.text(x, 166, age, "s", "middle")
    s.star(560, 70, 9, "c3"); s.text(576, 66, "driver", "s")
    s.cluster(690, 100, 46, 32, lambda a, b: "c1", r=5)
    s.text(690, 166, "61 歲診斷", "s", "middle")
    s.line(90, 184, 556, 184, "c1", 4)
    s.line(564, 184, 690, 184, "c2", 4)
    s.text(330, 206, "這段累積的突變，第一顆癌細胞全部帶著", "s", "middle")
    s.text(627, 206, "腫瘤期", "s", "middle")
    s.text(400, 236, "中位年齡病人，起始前就有的 passenger 突變", "h", "middle")
    for i, (name, v) in enumerate([("CLL（61 歲）", .68), ("子宮內膜樣癌（63 歲）", .57), ("大腸直腸癌（69 歲）", .51)]):
        y = 256 + i * 32
        s.text(200, y + 16, name, "s", "end")
        s.rect(214, y, 400, 20, "panel", r=3); s.rect(214, y, 400 * v, 20, "c1", r=3)
        s.text(622, y + 15, f"{v:.0%}", "b")
    s.text(400, 370, "上排的細胞和星星是示意；下排是論文估計值。胰臟癌沒有和年齡相關，沒有估。", "s", "middle")
    bk.fig(s, "起始前活得越久，主幹越長", "第一顆癌細胞出現前，正常幹細胞已經累積了一輩子的突變。這些突變每一顆癌細胞都有，所以都算進主幹。病人起始得越晚，主幹可能越長。",
           "論文估的是「起始前的突變占全部」，不是主幹比例。腫瘤期裡 sweep 之前的突變也會進主幹，所以主幹比例至少這麼高；「主幹因此變長」是推論。數字也很依賴假設的進展年數。",
           "Tomasetti 2013（TCGA／ICGC whole-exome，676 個腫瘤）：中位年齡病人有 68%、57%、51% 的 passenger 突變在起始前發生；子宮內膜樣癌若假設進展 20 年而不是 10 年，57% 變 46.5%。胰管上皮不自我更新，胰臟癌突變數和年齡沒有顯著相關（P = 0.18）。另見圖 {mtime:8} 的腎癌例子。",
           "還在爭論", ("TOM13", "E3-04"))

    # 3. A faster rate after the first cancer cell lengthens the branches.
    s = S("trunkwhy-3", 800, 380)
    s.text(400, 26, "起始前一樣；起始後速度變成 5 倍", "h", "middle")
    for x, title, k in [(200, "起始後速度不變", 2), (600, "起始後速度 × 5", 10)]:
        s.text(x, 60, title, "h", "middle")
        root(s, x, 86)
        a = (x, 206)
        edge(s, (x, 96), a, "c1", 5); stars_on(s, (x, 96), a, 9, 5, pad=.05)
        node(s, *a, "c1", 10)
        for dx, col in [(-110, "c2"), (110, "c3")]:
            e = (x + dx, 296)
            edge(s, (x, 216), e, "line2", 3)
            for i in range(k):
                tt = .1 + .8 * (i + .5) / k
                s.star(x + dx * tt, 216 + (296 - 216) * tt, 4.5)
            node(s, *e, col, 11)
    s.text(200, 334, "9 ÷（9 + 4）≈ 0.69", "b", "middle")
    s.text(600, 334, "9 ÷（9 + 20）≈ 0.31", "b", "middle")
    s.line(400, 44, 400, 346, "line", 1.5, True)
    s.text(400, 370, "5 倍取自 Gerstung 2020 的建模設定。星星數和比例是示意。", "s", "middle")
    bk.fig(s, "起始後突變變快，主幹比例變低", "如果癌細胞出現後突變變快，樹枝會多出很多突變，主幹沒變，比例就掉下來。示意算術：比例從 0.69 降到 0.31。",
           "論文用加速來把突變數換成年份，沒有分析加速會不會改變主幹比例；這張圖的連結是推論。作者也提醒，同一個現象可以是「早期的突變偏少」，不一定是「後期變多」。",
           "Gerstung 2020（PCAWG，2,583 個全基因組，short read）：CpG>TpG 突變在癌中估計上升「1–10 times」；建模時多數癌別「a typical increase of 5× … was chosen」，腦 2.5 倍、卵巢 7.5 倍。Extended Data 圖 9d：「depletion of early CpG>TpG mutations, rather than an inflation of late」。",
           "還在爭論", ("E3-03",))

    # 4. Different writers at different times.
    s = S("trunkwhy-4", 800, 380)
    s.text(400, 26, "同一棵樹分三段：早期 clonal、晚期 clonal、subclonal", "h", "middle")
    segs = [(80, 300, "早期 clonal"), (300, 520, "晚期 clonal"), (520, 740, "subclonal")]
    y0 = 110
    s.line(80, y0, 520, y0, "c1", 7)
    s.line(520, y0, 740, y0 - 40, "line2", 3); s.line(520, y0, 740, y0 + 40, "line2", 3)
    root(s, 70, y0)
    node(s, 520, y0, "c1", 10); node(s, 740, y0 - 40, "c2", 10); node(s, 740, y0 + 40, "c3", 10)
    for i in range(3):
        bx = 590 + i * 45
        dy = 40 * (bx - 520) / 220
        s.star(bx, y0 - dy - 12, 5.5, "c3" if i else "ink2")
        s.star(bx, y0 + dy + 12, 5.5, "c3" if i != 1 else "mut")
    for (a, b, name) in segs:
        s.text((a + b) / 2 if name != "subclonal" else 650, 72, name, "b", "middle")
    for i in range(6):
        s.star(110 + i * 32, y0 - 16, 6, "ink2" if i < 5 else "c3")
    for i in range(6):
        s.star(330 + i * 32, y0 - 16, 6, "ink2" if i < 2 else "c3")
    rows_ = [("吸菸類（SBS4，肺腺癌）", "早 → 晚", "× 0.43"), ("紫外線類（SBS7，黑色素瘤）", "早 → 晚", "× 0.16"),
             ("APOBEC 類（SBS2、13）", "早 → 晚", "× 2.0"), ("修復缺陷類（MMR）", "clonal → subclonal", "× 1.8")]
    s.text(60, 214, "比例的變化（中位數）", "h")
    for i, (name, when, fold) in enumerate(rows_):
        y = 246 + i * 28
        s.text(60, y, name, "s"); s.text(430, y, when, "s"); s.text(640, y, fold, "b")
    s.star(70, 362, 6, "ink2"); s.text(82, 367, "外來因素類", "s")
    s.star(200, 362, 6, "c3"); s.text(212, 367, "APOBEC 類", "s")
    s.text(320, 367, "上排星星是示意；下表是論文數字", "s")
    bk.fig(s, "不同時期，不同的突變來源", "有的突變來源主要在早期作用，例如吸菸和紫外線；有的在晚期變強，例如 APOBEC 和修復缺陷。早期來源強的腫瘤，主幹可能多一些突變；晚期來源強的，樹枝可能多一些。",
           "表中是「這類突變占該時期的比例」怎麼變，不是速度，也只算突變譜有明顯改變的樣本（早晚比 530 個）。後半句「主幹因此較長或較短」是推論，論文沒有算主幹比例。",
           "Gerstung 2020（PCAWG，short read）：肺腺癌 SBS4 中位數 0.43 倍（IQR 0.31–0.72）；黑色素瘤 SBS7 0.16 倍；APOBEC 從早期到晚期 clonal 2.0 倍（IQR 0.8–3.6，下緣小於 1）；修復缺陷類從 clonal 到 subclonal 1.8 倍（IQR 1.2–3.0）。",
           "還在爭論", ("E3-03",))

    # 5. Same trunk share, three histories.
    s = S("trunkwhy-5", 800, 370)
    s.text(400, 26, "三個腫瘤，主幹比例都是 6／8，原因不同", "h", "middle")
    for x, title, sub in [(140, "活得久", "起始前累積很多"), (400, "早期來源強", "例如吸菸"), (660, "瓶頸或 sweep", "一支取代全部")]:
        s.text(x, 62, title, "h", "middle"); s.text(x, 84, sub, "s", "middle")
        root(s, x, 108)
    # a) long pre-initiation: stars before the initiation mark.
    x = 140
    edge(s, (x, 118), (x, 236), "c1", 5)
    for i in range(6):
        s.star(x, 128 + i * 15 if i < 5 else 224, 5.5)
    s.line(x - 16, 214, x + 16, 214, "ink", 2); s.text(x + 22, 218, "起始", "s")
    # b) strong early signature.
    x = 400
    edge(s, (x, 118), (x, 236), "c1", 5)
    for i in range(6):
        s.star(x, 132 + i * 18, 5.5, "ink2" if i < 4 else "mut")
    # c) bottleneck: a former branch joins the trunk; its sibling is gone.
    x = 660
    edge(s, (x, 118), (x, 170), "c1", 5); edge(s, (x, 170), (x, 236), "c1", 5)
    for i in range(3):
        s.star(x, 130 + i * 15, 5.5)
    for i in range(3):
        s.star(x, 186 + i * 16, 5.5)
    edge(s, (x, 170), (x + 50, 210), "line2", 2, dash=True); s.xmark(x + 54, 214, 7, "mut", 2.5)
    s.text(x + 66, 218, "消失", "s")
    s.text(x - 14, 206, "這段原本是樹枝", "s", "end")
    for x in (140, 400, 660):
        node(s, x, 242, "c1", 9)
        for dx, col in [(-34, "c2"), (34, "c3")]:
            e = (x + dx, 292)
            edge(s, (x, 250), e, "line2", 2.5); stars_on(s, (x, 250), e, 1, 5, pad=.3); node(s, *e, col, 9)
    s.star(170, 346, 5.5, "ink2"); s.text(182, 351, "吸菸類", "s")
    s.text(250, 351, "星星數是示意。", "s")
    s.text(360, 351, "只看比例，三者分不出來。", "b")
    bk.fig(s, "同一個主幹比例，三種不同的歷史", "主幹長，可能是病人活得久、早期突變來源強，或後來經過瓶頸讓一支取代全部。三種歷史的主幹比例可以一樣。要分開它們，得看突變類型、年齡或治療紀錄。",
           "主幹比例是描述用的數字，不是單一機制。它也不直接決定後代怎麼長：影響後代的是主幹上「有哪些」突變（driver、mutator），不是「有幾個」。",
           "兒童治療後骨髓腫瘤（Bertrums 2024）：11 個用過鉑類藥的 bulk 樣本中 9 個有超過 500 個（655–2,652）鉑類 clonal 突變，作者推論 MRCA 在治療結束時或之後出現，也就是治療造成的瓶頸把這些突變放進主幹。PCAWG（Dentro 2021）：直線和分枝 read 對的樣本，突變總量沒有差異（p = 0.594）。",
           "還不知道", ("S24", "E3-13", "T41"))


def build(bk):
    shape(bk)
    why(bk)
