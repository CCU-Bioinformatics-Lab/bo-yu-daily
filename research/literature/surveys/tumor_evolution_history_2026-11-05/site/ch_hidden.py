"""Chapter "看到的不等於全部": the real history of a tumor versus the tree rebuilt from one bulk sample.

Added 2026-12-01. One mechanism per figure: the left panel is what really happened, the right panel is the tree
that one bulk sample gives. Same visual language as ch_a to ch_c: cells are circles, a mutation is a red star,
clones are green, purple and gold. Dashed means the paper gives no detail. Numbers marked 示意 are teaching numbers.
Facts and quotes for every figure: verify_ch_hidden.md. Papers: src_ch_hidden.md.
"""
import math
import random
from lib import S

LEFT, RIGHT = "真實發生的事", "一塊 bulk 重建出的樹"


def panels(name, h, lt=LEFT, rt=RIGHT):
    s = S(name, 800, h)
    s.rect(10, 8, 376, h - 16, "paper", "line", r=10)
    s.rect(414, 8, 376, h - 16, "paper", "line", r=10)
    s.text(198, 34, lt, "h", "middle")
    s.text(602, 34, rt, "h", "middle")
    s.arrow(388, h / 2, 412, h / 2, sw=2.5, head=8)
    return s


def node(s, x, y, fill="c1", label="", r=15, dash=False):
    if dash:
        s.circle(x, y, r, "panel2", "ink2", 1.5, dash=True)
    else:
        s.circle(x, y, r, fill, "cellline", 1.5)
    if label:
        s.text(x, y + 5, label, "b", "middle", "on" if not dash and fill != "normal" else None)


def root(s, x, y):
    s.circle(x, y, 11, "normal", "cellline", 1.5)


def edge(s, a, b, n=0, sw=3, dash=False, ra=12, rb=15, c="line2"):
    """An edge from a to b, trimmed at the two circles, with n red stars (mutations) spread along it."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = math.hypot(dx, dy)
    ux, uy = dx / L, dy / L
    p, q = (a[0] + ux * ra, a[1] + uy * ra), (b[0] - ux * rb, b[1] - uy * rb)
    s.line(*p, *q, c, sw, dash)
    for i in range(n):
        t = (i + 1) / (n + 1)
        s.star(p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t, 6)


def build(bk):
    bk.chapter("hidden", "看到的不等於全部",
               "上一章說過，bulk 資料只有比例，小 clone 和別區的 clone 都可能看不到。這一章把兩件事並排：左邊是腫瘤真正經歷的歷史，右邊是從一塊 bulk 樣本重建出的樹。"
               "兩者之間隔著好幾道關卡。有的讓樹變小、變直，有的讓樹多出假的 clone。")
    extinction(bk); sweep(bk); too_small(bk); one_biopsy(bk); how_many(bk)
    neutral_tail(bk); spatial_drift(bk); clustering(bk); pipelines(bk); funnel(bk)


def extinction(bk):
    s = panels("hidden-1", 360)
    r0, f = (198, 70), (198, 132)
    root(s, *r0); edge(s, r0, f, 2)
    for x, y in [(52, 205), (112, 222), (284, 222), (344, 205)]:
        edge(s, f, (x, y), 0, 2, dash=True, rb=10)
        node(s, x, y, r=10, dash=True); s.xmark(x, y, 6, "mut", 2.5)
    for x, c in [(158, "c2"), (238, "c3")]:
        edge(s, f, (x, 282), 1)
        node(s, x, 282, c)
    node(s, *f, "c1")
    s.text(198, 330, "6 個新 clone，4 個在長大前消失（示意）", "s", "middle")
    r1, f1 = (602, 70), (602, 140)
    root(s, *r1); edge(s, r1, f1, 2)
    for x, c in [(552, "c2"), (652, "c3")]:
        edge(s, f1, (x, 262), 1)
        node(s, x, 262, c)
    node(s, *f1, "c1")
    s.text(602, 330, "只看得到活下來的 2 個", "s", "middle")
    bk.fig(s, "新 clone 大多很快消失",
           "新 clone 一開始只有一顆細胞。分裂和死亡都靠運氣，大多數在長大之前就消失了。取樣時只剩活下來的，樹上看不到消失的那些。",
           "樹上的 clone 數不是腫瘤一生出現過的 clone 數。消失的 clone 連同它特有的突變一起不見，bulk 資料裡沒有它的痕跡。",
           "分支過程模型：一個新突變的家族最後全部死光的機率，約等於死亡率除以出生率（Durrett 2013 式 23）。在 Bozic 2010 的設定下約為 1 − 2s；代入 s = 1%（本站代入計算，示意），約 98% 的新 driver 家族會消失。這是數學模型，人類腫瘤量不到這個機率。",
           "還在爭論", ("T44",))


def sweep(bk):
    s = panels("hidden-2", 370)
    r0, f, A, B = (198, 62), (198, 132), (110, 215), (290, 215)
    root(s, *r0); edge(s, r0, f, 3)
    edge(s, f, A, 2); edge(s, f, B, 3)
    s.line(110, 232, 110, 288, "line2", 3, dash=True); s.xmark(110, 296, 8, "mut", 3)
    s.text(110, 324, "A 被擠掉", "s", "middle")
    s.line(290, 232, 290, 278, "c3", 6); s.circle(290, 296, 18, "c3", "cellline", 1.5)
    s.text(290, 336, "B 長滿整顆腫瘤", "s", "middle")
    node(s, *f, "c1"); node(s, *A, "c2", "A"); node(s, *B, "c3", "B")
    s.text(312, 196, "新 driver", "s")
    r1, g = (602, 62), (602, 272)
    root(s, *r1)
    s.line(602, 74, 602, 254, "line2", 3)
    for k in range(6):
        s.star(602, 92 + k * 29, 7)
    s.line(588, 165, 616, 165, "ink2", 1.5, dash=True)
    s.text(626, 126, "原本的樹幹 3 個", "s"); s.text(626, 214, "B 那支的 3 個", "s")
    s.circle(*g, 18, "c3", "cellline", 1.5)
    s.text(602, 336, "只剩一個 clone，樹幹變長", "s", "middle")
    bk.fig(s, "Sweep：贏家把其他 clone 擠掉",
           "一個 clone 帶著更好的 driver 長大，把其他 clone 擠掉。取樣時每個細胞都是它的後代，所以它那一支累積的突變也全部變成樹幹。",
           "樹幹長，不一定代表腫瘤開始前就累積了很多突變。樹幹上可能有一部分突變，是後來 sweep 的那一支帶進來的。",
           "Waclaw 2015 的 3D 空間模型：driver 只要有 1% 的優勢，而且細胞會死亡、被取代（turnover），遺傳多樣性就明顯下降；沒有 turnover 時，腫瘤異質得多。"
           "Coggan 2025 預印本的肺癌 3D 模型：只有細胞互相搶既有空間的模型會反覆 sweep；沒有競爭的模型，腫瘤開始後沒有 sweep。人類腫瘤裡 sweep 多常見，取決於這些假設。",
           "還在爭論", ("T43", "T29"))


def too_small(bk):
    s = panels("hidden-3", 380)
    s.text(198, 58, "NRPCC 10：每份染色體約 10 條 read（示意）", "s", "middle")
    r0, f, A, B = (198, 86), (198, 146), (120, 236), (286, 236)
    root(s, *r0); edge(s, r0, f, 2)
    edge(s, f, A, 2, rb=18); edge(s, f, B, 2, rb=10)
    node(s, *f, "c1"); node(s, *A, "c2", "A", r=18); node(s, *B, "c3", "", r=10)
    s.text(220, 151, "CCF 100%", "s")
    s.text(286, 240, "B", "b", "middle")
    s.text(120, 276, "A：CCF 60%", "s", "middle"); s.text(120, 296, "10 × 0.6 = 6 條", "n", "middle")
    s.text(286, 276, "B：CCF 8%", "s", "middle"); s.text(286, 296, "10 × 0.08 ≈ 1 條", "n", "middle")
    s.path("M112 314 L118 320 L129 307", "stok", 3.5); s.xmark(286, 315, 6, "mut", 3)
    s.text(198, 350, "少於 3 條 read，通常叫不到這個突變", "s", "middle")
    r1, f1, A1 = (602, 86), (602, 156), (602, 246)
    root(s, *r1); edge(s, r1, f1, 2); edge(s, f1, A1, 2, rb=18)
    node(s, *f1, "c1"); node(s, *A1, "c2", "A", r=18)
    s.text(602, 300, "B 不見了", "b", "middle")
    s.text(602, 324, "原本的分岔，看起來變成一條直線", "s", "middle")
    bk.fig(s, "測不到的小 clone：分岔變直線",
           "小 clone 的突變只在很少的 read 上。read 太少就叫不到突變，這個 clone 從樹上消失。如果它原本是兄弟分支，分岔的樹看起來就變成一條直線。",
           "測不到不等於不存在。就算 clone 被測到，它的低頻突變也會漏掉一部分。圖 {seeing:6} 看的是 read，這張看的是樹變成什麼樣子。",
           "PCAWG（Dentro 2021，1,705 個 WGS 腫瘤，nrpcc ≥ 10）：只夠力偵測 CCF ≥ 30% 的 subclone；已偵測到、CCF < 30% 的 subclone，平均漏掉 21% 的 SNV。同一篇用 phasing 直接看時，兩個 subclone 是兄弟的機率是親子的 3.11 倍。"
           "Tarabichi 2021：預期的突變 read 數 = NRPCC × CCF，少於 3 條通常叫不到；二倍體、purity 50% 時，NRPCC 10 約是 40×。SMC-Het 模擬（Salcedo 2025）：樹越深、真實 subclone 越多，多數演算法越低估 subclone 數。全部是 short read。",
           "確定", ("E1-10", "T24", "T21"))


def one_biopsy(bk):
    s = panels("hidden-4", 380)
    def col(a, b):
        if a < -.08:
            return "c2"
        return "c3" if a > .08 else "c1"
    s.cluster(118, 192, 92, 112, col, 6.5)
    s.rect(42, 160, 54, 54, None, "ink", r=3, sw=3)
    s.rect(49, 134, 40, 22, "paper", "ink", r=4, sw=1.2); s.text(69, 150, "切片", "b", "middle")
    r0, f, P, G = (298, 76), (298, 136), (254, 226), (342, 226)
    root(s, *r0); edge(s, r0, f, 2); edge(s, f, P, 2); edge(s, f, G, 2)
    node(s, *f, "c1"); node(s, *P, "c2"); node(s, *G, "c3")
    s.text(254, 258, "左半邊", "s", "middle"); s.text(342, 258, "右半邊", "s", "middle")
    s.text(198, 348, "切片只在紫色那一區", "s", "middle")
    r1, g = (602, 76), (602, 262)
    root(s, *r1)
    s.line(602, 88, 602, 244, "line2", 3)
    for k in range(4):
        s.star(602, 112 + k * 34, 7)
    s.line(588, 162, 616, 162, "ink2", 1.5, dash=True)
    s.text(626, 132, "綠色的樹幹 2 個", "s"); s.text(626, 200, "紫色的 2 個", "s")
    s.circle(*g, 18, "c2", "cellline", 1.5)
    s.text(602, 310, "紫色的突變被當成樹幹", "b", "middle")
    s.text(602, 334, "金色那群沒有出現", "s", "middle")
    bk.fig(s, "一塊切片：別區的 clone 不見，本區的 clone 變樹幹",
           "一塊切片只來自腫瘤的一個角落。別區的 clone 不在樣本裡，樹上就沒有它。這一區剛好長滿的 clone，它的突變在樣本裡每個細胞都有，於是被當成樹幹。",
           "這叫 illusion of clonality：切片裡的 clonal，不等於整顆腫瘤的 clonal。圖 {seeing:7} 看的是兩塊切片的資料，這張看的是樹變成什麼樣子。",
           "Liu 2020（10 個多區域前列腺癌，short read WGS，PhyloWGS）：多區域平均找到 4.6 ± 2.4 個 subclone，單一區域只有 2.0 ± 0.9 個；單一區域叫成 clonal 的 SNV，多區域重建後只有 66.6 ± 29.8% 仍是 clonal。"
           "Sun 2017 的 3D 模型：超過 70% 的 subclonal SNV 只在一個區域。Tarabichi 2021 指南：單區域 bulk 會系統性低估 subclone 數，局部占優勢的 subclone 會被誤認成 clonal。",
           "確定", ("T23", "T46", "T24"))


def how_many(bk):
    s = panels("hidden-5", 360, "紫色 subclone 占 90%（示意）", "平均要切幾塊才找到反例")
    def col(a, b):
        return "c1" if a > .62 and b > -.2 else "c2"
    s.cluster(160, 196, 130, 116, col, 6.5)
    random.seed(3)
    spots = [(60, 120), (120, 104), (176, 112), (82, 176), (140, 168), (196, 178), (70, 236), (130, 244), (190, 262), (250, 236)]
    for x, y in spots:
        hit = x > 240
        s.rect(x - 11, y - 11, 22, 22, None, "ink", r=2, sw=3 if hit else 2)
    s.text(198, 66, "10 塊切片，只有 1 塊沒有紫色", "s", "middle")
    s.text(198, 336, "其他 9 塊都會把紫色當成樹幹", "s", "middle")
    for i, (f, n) in enumerate([(.5, 2), (.9, 10)]):
        y = 92 + i * 104
        s.text(434, y, f"最大的 subclone 占 {f:.0%}", "b")
        for k in range(n):
            s.rect(436 + k * 33, y + 16, 26, 26, "c2" if k < n - 1 else "c1", "cellline", r=3, sw=1)
        s.text(434, y + 66, f"1 ÷ (1 − {f:g}) = 平均 {n} 塊", "n")
    s.text(602, 330, "占得越多，越要切很多塊", "s", "middle")
    bk.fig(s, "最大的 subclone 越大，越像樹幹",
           "要知道一個突變是不是真的樹幹，至少要切到一塊沒有它的地方。最大的 subclone 占得越多，這種地方越少，就要切越多塊。",
           "切兩三塊都看到同一批突變，不保證它們是樹幹。如果有一個 subclone 幾乎長滿整顆腫瘤，大部分切片都會把它算進樹幹。",
           "Opasic 2019（中性的空間模型與數學推導）：判斷 truncal 突變的準確度，主要由診斷時最大的 subclone 占比 f 決定。平均要 1 ÷ (1 − f) 塊樣本，才有一塊不含它；f > 0.9 時至少要 10 塊。最大 subclone 低於 f = 0.1 時，兩塊就有超過 98% 的機率判對。",
           "確定", ("T48",))


def neutral_tail(bk):
    s = panels("hidden-6", 370)
    r0, f = (198, 62), (198, 126)
    root(s, *r0); edge(s, r0, f, 3)
    random.seed(8)
    for k in range(12):
        ang = math.radians(200 + k * 140 / 11 + 0)
        L = random.uniform(70, 150)
        x, y = 198 + math.cos(ang) * L * 1.15, 126 - math.sin(ang) * L
        y = min(y, 290)
        edge(s, f, (x, y), 1, 2, rb=6)
        s.circle(x, y, 6, "c1", "cellline", 1)
    node(s, *f, "c1")
    s.text(198, 324, "沒有天擇：很多小分支，各自只在少數細胞", "s", "middle")
    r1, f1, a, b = (602, 62), (602, 126), (602, 202), (602, 272)
    root(s, *r1); edge(s, r1, f1, 3); edge(s, f1, a, 2); edge(s, a, b, 2)
    node(s, *f1, "c1"); node(s, *a, "c2"); node(s, *b, "c3")
    s.rect(568, 176, 206, 124, None, "mut", r=8, sw=2, dash=True)
    s.text(626, 207, "叫出的 subclone 1", "s"); s.text(626, 277, "叫出的 subclone 2", "s")
    s.text(602, 326, "虛線框：真實不存在的 clone", "s", "middle")
    bk.fig(s, "中性尾巴被當成 clone",
           "沒有天擇時，新突變各自只在一小群細胞裡，數量很多、比例很低，在 VAF 上形成一條尾巴（圖 {seeing:5}）。深度不夠時，尾巴被抽樣成幾個小峰，分群軟體把它們當成 subclone。",
           "樹上的 clone 越多，不一定代表腫瘤越複雜。尾巴被切成 clone 時，clone 數和 subclonal 突變數都會被高估。",
           "Caravagna 2020（MOBSTER，模擬加公開資料再分析）：深度低於 90–100× 或 purity 低時，尾巴容易被誤當成 subclone；PCAWG 中位深度 45×、purity 65%，作者認為解析度不足。SMC-Het（Salcedo 2025）：深度高於 64× 時，尾巴也會讓演算法多叫 subclone。"
           "Williams 2016 的中性模型裡，subclonal 突變不分成一群一群，而是 1／f 的連續分布。用 VAF 形狀判斷中性是否可靠，Tarabichi 2018 提出反對意見。全部是 short read。",
           "還在爭論", ("T25", "T21", "T45", "E1-02"))


def spatial_drift(bk):
    s = panels("hidden-7", 390)
    cx, cy, R = 150, 204, 112
    def col(a, b):
        ang = math.degrees(math.atan2(b, a))
        return "c2" if -32 < ang < 18 and a * a + b * b > .12 else "c1"
    s.cluster(cx, cy, R, R, col, 6.5)
    for k in range(10):
        ang = math.radians(k * 36 + 10)
        s.arrow(cx + math.cos(ang) * (R + 4), cy + math.sin(ang) * (R + 4), cx + math.cos(ang) * (R + 26), cy + math.sin(ang) * (R + 26), sw=2, head=7)
    s.rect(212, 176, 34, 34, None, "ink", r=2, sw=3)
    s.rect(209, 152, 40, 22, "paper", "ink", r=4, sw=1.2); s.text(229, 168, "切片", "b", "middle")
    s.text(198, 366, "只有邊緣的細胞在分裂；紫色只是剛好在前線", "s", "middle")
    r1, f1, a = (602, 76), (602, 150), (602, 250)
    root(s, *r1); edge(s, r1, f1, 2); edge(s, f1, a, 3)
    node(s, *f1, "c1"); node(s, *a, "c2")
    s.text(602, 300, "看起來像被天擇的 subclone", "b", "middle")
    s.text(602, 324, "其實它沒有任何生長優勢", "s", "middle")
    bk.fig(s, "空間的運氣，看起來像天擇",
           "如果只有腫瘤邊緣的細胞在分裂，剛好站在前線的細胞會留下一大片後代。切到這一片，它的突變比例偏高，在 VAF 上形成一群，看起來像一個被天擇的 subclone。",
           "VAF 上的一群突變，不一定是被天擇的 clone；也可能只是空間位置的運氣。",
           "Chkhaidze 2019（2D 和 3D 空間模型）：邊緣驅動的成長下，取樣偏差會產生明顯的突變群，但它們不對應被天擇的 subclone，讓真實的 clone 樹難以重建；用這些資料推得的突變速率最高比真值高 10 倍。這是模型結果，參數是示範值，原文沒有量人類腫瘤裡多常發生。",
           None, ("T47",))


def clustering(bk):
    s = panels("hidden-8", 440)
    rows = [("兩群比例相近 → 合併", 50), ("CCF 接近 100% → 併進樹幹", 180), ("一群 → 切成兩群", 310)]
    for t, y0 in rows:
        s.text(24, y0 + 14, t, "b")
    # Row 1: two close siblings merge.
    y0 = 50
    F, A, B = (62, y0 + 66), (180, y0 + 40), (180, y0 + 96)
    edge(s, F, A, 1, 2); edge(s, F, B, 1, 2)
    node(s, *F, "c1"); node(s, *A, "c2", "A"); node(s, *B, "c3", "B")
    s.text(204, y0 + 45, "CCF 40%", "s"); s.text(204, y0 + 101, "CCF 35%", "s")
    F1, M = (462, y0 + 66), (580, y0 + 66)
    edge(s, F1, M, 2, 2); node(s, *F1, "c1"); node(s, *M, "c2")
    s.text(604, y0 + 62, "一群，CCF 約 38%", "s"); s.text(604, y0 + 82, "A、B 分不開", "s")
    # Row 2: a near-clonal subclone joins the trunk.
    y0 = 180
    F, A = (62, y0 + 62), (180, y0 + 62)
    edge(s, F, A, 2, 2); node(s, *F, "c1"); node(s, *A, "c2", "A")
    s.text(62, y0 + 98, "100%", "s", "middle"); s.text(180, y0 + 98, "90%", "s", "middle")
    s.circle(480, y0 + 62, 17, "c1", "cellline", 1.5)
    s.text(508, y0 + 58, "一群：樹幹", "s"); s.text(508, y0 + 78, "A 的突變也算進去", "s")
    # Row 3: one clone split in two. How the parts are arranged is not described, so the second part is dashed.
    y0 = 310
    F, A = (62, y0 + 62), (180, y0 + 62)
    edge(s, F, A, 2, 2); node(s, *F, "c1"); node(s, *A, "c2", "A")
    s.text(180, y0 + 98, "CCF 50%", "s", "middle")
    F1, A1, A2 = (462, y0 + 62), (580, y0 + 38), (580, y0 + 92)
    edge(s, F1, A1, 1, 2); edge(s, F1, A2, 1, 2, dash=True)
    node(s, *F1, "c1"); node(s, *A1, "c2"); node(s, *A2, dash=True)
    s.text(604, y0 + 43, "A 的一半", "s"); s.text(604, y0 + 97, "另一半（位置原文沒說）", "s")
    bk.fig(s, "分群出錯：合併和拆開",
           "分群軟體只看每個突變的比例。比例相近的兩群會被併成一群；CCF 接近 100% 的 subclone 會被併進樹幹；有的方法也會把一群拆成兩群。",
           "分群結果裡的「一群」是一群突變，不一定對應一群細胞。",
           "Tarabichi 2021 指南：兩個 subclone 的比例相近時，沒有額外資訊（例如更多樣本），分群演算法會把它們合併。Miller 2014（SciClone，一例 AML）：只分析原發樣本時，最高頻的一群看起來是一個 founding clone；加入復發樣本後，它被拆成三群。"
           "SMC-Het（Salcedo 2025，模擬）：各演算法各有合併或拆開節點的傾向；拆開後的節點怎麼排，正文沒有細節。",
           "確定", ("T24", "T28", "T21"))


def pipelines(bk):
    s = S("hidden-9", 800, 340)
    def col(a, b):
        return "c2" if a > .2 else "c1"
    s.cluster(70, 150, 50, 50, col, 6)
    s.text(70, 226, "同一份 WGS", "s", "middle")
    s.arrow(126, 150, 168, 150, sw=2.5)
    names = ["PhyloWGS", "PyClone", "DPClust", "SciClone"]
    rows = ["SomaticSniper＋TITAN", "SomaticSniper＋Battenberg", "MuTect＋TITAN", "MuTect＋Battenberg"]
    grid = [[2, 1, 2, 1], [1, 1, 2, 1], [2, 3, 2, 4], [2, 3, 2, 3]]
    fill = {1: "panel2", 2: "c1", 3: "c2", 4: "c3"}
    x0, y0, cw, rh = 352, 66, 104, 48
    s.text(x0 + 2 * cw, 28, "重建演算法", "h", "middle")
    s.text(x0 - 12, 50, "突變偵測＋CNA 工具", "s", "end")
    for j, n in enumerate(names):
        s.text(x0 + j * cw + cw / 2, 52, n, "s", "middle")
    for i, (r, vals) in enumerate(zip(rows, grid)):
        y = y0 + i * rh
        s.text(x0 - 12, y + 27, r, "s", "end")
        for j, v in enumerate(vals):
            s.rect(x0 + j * cw + 4, y + 4, cw - 8, rh - 8, fill[v], r=5)
            s.text(x0 + j * cw + cw / 2, y + 31, f"{v} 群", "b", "middle", None if v == 1 else "on")
    s.text(400, 288, "16 條流程：7 條說 2 群，其他說 1、3、4 群（示意）", "t", "middle")
    s.text(400, 316, "用 SomaticSniper 的偏向少群，用 MuTect 的偏向多群", "s", "middle")
    bk.fig(s, "同一份資料，不同軟體給不同 clone 數",
           "同一個腫瘤的同一份定序資料，換一套突變偵測工具或重建軟體，得到的 clone 數就不一樣。這不是腫瘤變了，是方法不同。",
           "論文裡的 clone 數是「這套流程的答案」，不是腫瘤的固定屬性。跨研究比 clone 數前，要先看用了哪一套流程。",
           "Liu 2020（293 個局部前列腺癌，單一區域 short read WGS；4 種突變偵測組合 × 4 種重建演算法 = 16 條流程）：每個腫瘤中位只有 7／16 條流程同意 subclone 數；隨機兩條流程平均差 1.1 ± 1.3 個。用 SomaticSniper 和 Battenberg 的流程偏向只有一群；用 MuTect 的偏向多群，subclonal SNV 多一個數量級，clonal SNV 數差不多。",
           "確定", ("T23",))


def funnel(bk):
    s = S("hidden-10", 800, 360)
    cols = [80, 240, 400, 560, 720]
    heads = ["真實歷程", "取樣時還活著", "切到的那一塊", "測得到的", "分群之後"]
    counts = ["6 個 clone", "4 個", "3 個", "2 個", "2 個（1 個是假的）"]
    for x, h, c in zip(cols, heads, counts):
        s.text(x, 34, h, "h", "middle")
        s.text(x, 300, c, "b", "middle")
    for x in cols[:-1]:
        s.arrow(x + 64, 160, x + 98, 160, sw=2.5, head=8)
    def tree(cx, show):
        r0, F = (cx, 62), (cx, 108)
        root(s, *r0); edge(s, r0, F, 0, 2.5, rb=13)
        kids = {"A": (cx - 30, 172, "c2"), "B": (cx + 30, 172, "c3"), "X1": (cx - 46, 146, None), "X2": (cx + 46, 146, None)}
        for k in show:
            if k in kids:
                x, y, c = kids[k]
                dead = c is None
                edge(s, F, (x, y), 0, 2.5, dash=dead, ra=13, rb=11)
                if dead:
                    node(s, x, y, r=10, dash=True); s.xmark(x, y, 5, "mut", 2.5)
                else:
                    node(s, x, y, c, r=12)
        if "A2" in show:
            ax = kids["A"][0]
            edge(s, (ax, 172), (ax, 236), 0, 2.5, ra=12, rb=8)
            s.circle(ax, 236, 8, "c2", "cellline", 1.2)
        node(s, *F, "c1", r=13)
    tree(cols[0], ["A", "B", "X1", "X2", "A2"])
    tree(cols[1], ["A", "B", "A2"])
    tree(cols[2], ["A", "A2"])
    tree(cols[3], ["A"])
    # Last stage: A joined the trunk; a neutral tail became a fake clone.
    x = cols[4]
    root(s, x, 62); edge(s, (x, 62), (x, 120), 0, 2.5, rb=14)
    s.circle(x, 120, 14, "c2", "cellline", 1.5)
    edge(s, (x, 120), (x, 196), 0, 2.5, ra=14, rb=12)
    s.circle(x, 196, 12, "c3", "mut", 2.5, dash=True)
    s.text(x, 232, "尾巴叫出的 clone", "s", "middle")
    s.text(x - 20, 125, "A 併進樹幹", "s", "end")
    s.text(400, 340, "每一關都可能讓樹變小、變直；分群又可能多加假的 clone（示意）", "t", "middle")
    bk.fig(s, "從真實歷程到觀測的樹：一關一關",
           "把前面的機制串起來看。真實歷程有 6 個 clone、有分岔；經過滅絕、切片、偵測下限和分群，一塊 bulk 樣本最後只看到一條直線，還多了一個假的 clone。",
           "觀測到的 clone 數和樹形，是「演化過程」加上「觀測過程」一起產生的結果。只看最後的樹，分不出是哪一關造成的。",
           "PCAWG（Dentro 2021，short read WGS）用 phasing 直接看兩個 subclone 的關係：兄弟是親子的 3.11 倍（95% 信賴區間 1.71–7.50）；TRACERx 肺癌多區域樹是 2.86 倍。真實歷程偏向分岔。單一區域 bulk 會系統性低估 subclone 數（Tarabichi 2021）；前列腺癌單一區域只找到多區域不到一半的 subclone（Liu 2020）。這張圖把前幾張的機制串在一起，是示意，不是某一顆腫瘤的資料。",
           "確定", ("E1-10", "T24", "T23"))
