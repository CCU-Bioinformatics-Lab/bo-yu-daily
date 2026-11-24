"""Act 3: how different cancers evolve. Patterns across cancers, then one timeline per cancer type.

Added 2026-11-07. Source: research/literature/surveys/cancer_type_evolution_2026-11-07/summary.md (IDs C-01..C-41).
Almost all of these studies are short read; they are biology, not simulator settings.
"""
from lib import S, width
from ch_c import edge, tree_node
import ch_e_trees


# ---- Patterns across cancers ----

def years_before(bk):
    rows = [("腎透明細胞癌", 30, 50, "t(3;5)／3p 丟失 → 診斷：30–50 年", "鐘"),
            ("大腸直腸癌", 17, None, "大 adenoma → 晚期癌：約 17 年", "鐘"),
            ("胰臟癌", 15, None, "起始突變 → 有轉移能力：至少 15 年", "模"),
            ("卵巢腺癌", 10, None, "WGD → 診斷：中位數 10 年以上", "鐘"),
            ("卵巢癌（HGSOC）", 6.5, None, "STIC → 卵巢癌起始：平均 6.5 年", "模"),
            ("膠質母細胞瘤", 7, None, "起源 → 診斷：最多 7 年", "模")]
    n = len(rows)
    s = S("pat-1", 800, 96 + 50 * n + 70)
    x0, x1, ymax = 230, 740, 50
    def X(y):
        return x0 + (x1 - x0) * y / ymax
    s.text(400, 28, "幾個步驟之間，推估相隔多少年", "h", "middle")
    for yr in (0, 10, 20, 30, 40, 50):
        s.line(X(yr), 48, X(yr), 64 + 50 * n, "line", 1)
        s.text(X(yr), 84 + 50 * n, f"{yr}", "n", "middle")
    s.text(485, 106 + 50 * n, "年", "s", "middle")
    for i, (name, lo, hi, note, ev) in enumerate(rows):
        y = 78 + i * 50
        s.text(30, y + 5, name, "b")
        s.rect(X(0), y - 7, X(lo) - X(0), 14, "c2" if i % 2 == 0 else "c1", r=7)
        if hi:
            s.rect(X(lo), y - 7, X(hi) - X(lo), 14, "c2", r=7, op=.4)
        if note.find("至少") >= 0 or note.find("以上") >= 0:
            s.arrow(X(lo) + 4, y, X(lo) + 30, y, c="ink2", sw=2, head=6)
        s.text(X(0) + 2, y - 13, note, "s")
        s.rect(196, y - 11, 22, 22, "paper", "ink2", r=4, sw=1.2)
        s.text(207, y + 5, ev, "s", "middle")
    s.rect(30, 124 + 50 * n, 740, 34, "panel", r=6)
    s.text(400, 146 + 50 * n, "神經母細胞瘤：最早可在懷孕前三個月就出現染色體數目異常（分子時鐘）", "t", "middle")
    bk.fig(s, "很多步驟之間，相隔很多年", "很多癌症的關鍵步驟之間，推估相隔好幾年到幾十年。病人看到腫瘤時，它其實已經演化很久。",
           "每條 bar 量的起點和終點都不一樣，不能直接互相比較；只有腎癌、卵巢腺癌 WGD、膠質母細胞瘤三條是「到診斷」的時間。方塊是推估方法：鐘＝分子時鐘，模＝數學模型。往右的箭頭表示「至少這麼久」。",
           "腎癌 t(3;5) 見於 36% 病人，多數在兒童或青少年期；大腸 17 年用了突變數加臨床觀察；胰臟只有 7 名第四期病人；卵巢腺癌的 WGD 時間只算有 WGD 的腫瘤，即使假設突變速率快 20 倍仍成立；STIC 平均 6.5 年（1.4–10.7）。幾乎都是 short read。", "確定",
           ("C-01", "C-04", "C-10", "C-16", "C-19", "C-21", "C-29"))


def trunk_drivers(bk):
    s = S("pat-2", 800, 300)
    s.text(400, 28, "PCAWG：每個突變發生在演化的哪個時期", "h", "middle")
    parts = [("early clonal", "c1"), ("late clonal", "c4"), ("clonal，時期不明", "panel3"), ("subclonal", "c2")]
    bars = [("全部點突變（4,700 萬）", [22, 7, 53, 17]), ("driver 點突變（5,913）", [29, 5, 56, 8])]
    x0, W = 230, 520
    for i, (name, vals) in enumerate(bars):
        y = 70 + i * 70
        s.text(30, y + 20, name, "b")
        x = x0
        for (lab, col), v in zip(parts, vals):
            w = W * v / 100
            s.rect(x, y, w - 2, 30, col, r=3)
            if v >= 7:
                s.text(x + w / 2, y + 20, f"{v}%", "s", "middle", None if col == "panel3" else "on")
            x += w
    for k, (lab, col) in enumerate(parts):
        s.rect(230 + k * 135, 214, 16, 12, col, r=2)
        s.text(252 + k * 135, 225, lab, "s")
    s.text(400, 270, "driver 比一般突變更集中在早期：樹幹上的 driver 多，樹枝上的少", "t", "middle")
    bk.fig(s, "Driver 大多在樹幹上", "PCAWG 2,583 個樣本的全基因組資料顯示：driver 突變比一般突變更常在早期出現。後來長出的分枝，多半帶的是一般突變。",
           "「subclonal 少」不代表 subclone 少。1,705 個有足夠檢測力的樣本中 95.1% 測得到 subclone（作者稱為保守下界），但 85% 有 subclone 的樣本找不到 subclonal driver。另一組 3,933 個 driver 中，9.0% 是 subclonal。",
           "TP53、KRAS 在 early clonal 富集 12 倍、8 倍；一半的 early clonal driver 只落在 9 個基因，晚期分散到約 35 個。subclonal dN/dS > 1，作者認為是選擇。short read WGS，腫瘤 ≥ 30x。", "確定", ("C-01", "C-02"))


def modes_map(bk):
    s = S("pat-3", 800, 330)
    cols = [("一步一步", ["黑色素瘤", "大腸 adenoma"]),
            ("分枝", ["肺癌（樹幹後）", "腎癌（部分亞型）", "膀胱癌（很早）"]),
            ("一次或幾次爆發", ["三陰性乳癌", "胰臟癌（約 2/3）", "前列腺癌（幾次）"]),
            ("一起長大", ["大腸癌（Big Bang）", "肝癌（只有 1 個腫瘤）"]),
            ("治療後換主角", ["CLL", "AML"])]
    for i, (name, cancers) in enumerate(cols):
        cx = 88 + i * 156
        s.rect(cx - 72, 20, 144, 296, "panel", r=10)
        s.text(cx, 48, name, "b", "middle")
        if i == 0:
            pts = [(cx, 72), (cx, 102), (cx, 132), (cx, 162)]
            for a, b in zip(pts, pts[1:]):
                edge(s, a, b)
            for p, c in zip(pts, ["normal", "c1", "c2", "c3"]):
                s.circle(*p, 9, c, "cellline", 1)
        elif i == 1:
            a, b, c, d, e = (cx, 76), (cx - 30, 116), (cx + 30, 116), (cx - 46, 158), (cx - 14, 158)
            for p, q in [(a, b), (a, c), (b, d), (b, e)]:
                edge(s, p, q)
            for p, col in [(a, "c1"), (b, "c2"), (c, "c3"), (d, "c4"), (e, "c2")]:
                s.circle(*p, 9, col, "cellline", 1)
        elif i == 2:
            s.circle(cx - 40, 120, 9, "normal", "cellline", 1)
            s.arrow(cx - 28, 120, cx - 6, 120, sw=2, head=6)
            for k in range(8):
                s.star(cx + 18 + (k % 4) * 9 - 13, 106 + (k // 4) * 14, 6)
            s.text(cx + 14, 160, "很多改變同時發生", "s", "middle")
        elif i == 3:
            def mix(dx, dy):
                return ["c1", "c2", "c3"][int((dx + 1) * 7 + (dy + 1) * 5) % 3]
            s.cluster(cx, 122, 50, 40, mix, r=5)
        else:
            for k, h in enumerate([50, 20]):
                s.rect(cx - 50 + k * 18, 170 - h, 14, h, "c1", r=2)
            s.rect(cx - 6, 80, 4, 90, "drug", r=2)
            for k, h in enumerate([8, 60]):
                s.rect(cx + 10 + k * 18, 170 - h, 14, h, "c2", r=2)
            s.text(cx - 4, 74, "藥", "s", "middle")
        for k, c in enumerate(cancers):
            s.text(cx, 214 + k * 26, c, "s", "middle")
    bk.fig(s, "不同癌症，不同的演化模式", "沒有一種模式適用所有癌症。有的一步一步走，有的很早分枝，有的染色體一次大爆發，有的從一開始就一起長大，有的在治療後換成另一群細胞當主角。",
           "同一種癌症也可能有好幾種模式。這張圖只放文獻裡最常拿來當例子的那一種。",
           "大腸癌 15 個腫瘤 349 個腺體沒有看到 sweep；TNBC 12 人的單細胞看不到漸進的中間細胞；胰臟癌 2/3 有分裂錯誤造成的複雜重排，但另一篇認為是逐步累積；CLL 化療後 10/12 出現 clonal evolution；AML 復發時 founding clone 都還在。肝癌那格只來自一個腫瘤。食道腺癌原文寫有兩條路徑，所以沒放進任何一欄。", "還在爭論",
           ("C-04", "C-05", "C-07", "C-11", "C-13", "C-15", "C-16", "C-17", "C-20", "C-24", "C-25", "C-36", "C-40"))


def parallel_haps(bk):
    s = S("pat-4", 800, 300)
    s.text(400, 28, "例子：同一段染色體，兩群細胞丟掉的是不同條", "h", "middle")
    for cx, lost, name, col in [(200, "dad", "clone 1：掉爸爸那段", "c2"), (600, "mom", "clone 2：掉媽媽那段", "c3")]:
        s.cell(cx, 120, 64, col)
        for c, y in [("dad", 104), ("mom", 136)]:
            if c == lost:
                s.bar(cx - 46, y, 40, c)
                s.bar(cx - 6, y, 52, c, dash=True)
            else:
                s.bar(cx - 46, y, 92, c)
        s.text(cx, 214, name, "b", "middle")
    s.text(400, 124, "同一個腫瘤", "s", "middle")
    s.rect(40, 236, 720, 50, "panel", r=8)
    s.text(400, 258, "在一個單細胞研究裡，每個卵巢癌和三陰性乳癌樣本都至少有一處", "t", "middle")
    s.text(400, 278, "平行事件包含增加；常只占很少的細胞", "s", "middle")
    bk.fig(s, "不同 clone，打到不同的親代染色體", "同一段染色體，可以在兩群細胞裡各自改變一次：一群改到爸爸那條，另一群改到媽媽那條（增加或丟失）。這叫平行演化，在多篇研究裡都看得到。",
           "這和「固定偏向爸爸或媽媽」是兩回事。每一次丟哪條可以是隨機的，但同一個腫瘤裡會發生不只一次。",
           "單細胞研究（7 例 TNBC＋16 例 HGSC，多為 PDX）：每個樣本至少一個 parallel haplotype-specific CNA，但平均只有 6%（clonal）、15%（subclonal）、7%（rare）的片段有。22 癌種 394 個腫瘤的多樣本研究稱之為 MSAI，WGD 腫瘤較多；37% 腫瘤有基因層級的平行事件。乳癌 WGS 只有一個腫瘤的 chr2 是「兩條各被等比例細胞丟掉」。單細胞研究也用 nanopore 驗證了部分重排。", "確定", ("C-03", "C-12", "C-14"))


def parent_controversy(bk):
    s = S("pat-5", 800, 330)
    s.text(200, 28, "神經母細胞瘤：1p36 掉的是哪一條", "h", "middle")
    s.text(600, 28, "Wilms 腫瘤：11p15 用哪一份", "h", "middle")
    s.line(400, 16, 400, 316, "line", 1.5)
    for k, (study, mom, dad, note) in enumerate([("Caron 1993", 13, 2, "15 例"), ("Hogarty 2002", 13, 16, "29 例，P = 0.58")]):
        y = 70 + k * 92
        s.text(40, y, study, "b")
        s.text(360, y, note, "s", "end")
        W = 320
        tot = mom + dad
        s.rect(40, y + 12, W * mom / tot, 26, "mom", r=3)
        s.rect(40 + W * mom / tot, y + 12, W * dad / tot, 26, "dad", r=3)
        s.text(46, y + 30, f"媽媽 {mom}", "s", "start", "on")
        s.text(40 + W - 6, y + 30, f"爸爸 {dad}", "s", "end", "on")
    s.lines(40, 240, ["Caron 2001：205 例；偏媽媽只出現在", "MYCN 單拷貝的小缺失（P = 0.0002）"], "s", "start", 18)
    s.text(200, 298, "結果不一致，偏向只出現在特定類型", "t", "middle")
    s.text(600, 66, "正常細胞", "b", "middle")
    for k, (gene, on) in enumerate([("H19", "mom"), ("IGF2", "dad")]):
        y = 96 + k * 44
        s.text(450, y + 5, gene, "b")
        s.bar(510, y, 60, "dad"); s.bar(590, y, 60, "mom")
        s.circle(540 if on == "dad" else 620, y, 9, "paper", "ink", 2)
        s.text(540 if on == "dad" else 620, y + 4, "✓", "s", "middle")
    s.text(600, 200, "只用其中一份 = imprinting", "s", "middle")
    s.text(600, 236, "Wilms：沒有 11p LOH 的腫瘤裡，69% 的", "s", "middle")
    s.text(600, 256, "H19 或 IGF2 兩份都打開", "s", "middle")
    s.text(600, 290, "偏向只在印記區有機制解釋", "t", "middle")
    bk.fig(s, "固定偏向爸爸或媽媽嗎？兩種兒童腫瘤的例子", "在這兩種兒童腫瘤裡，只有印記區看到和爸媽來源有關的機制：那裡的基因本來就只用其中一份，所以丟哪一條結果不同。神經母細胞瘤 1p36 偏媽媽的結果，在不同研究和不同缺失類型之間不一致。",
           "其他癌症有沒有固定偏向，這四篇沒有研究；不能把這裡的結果推到其他癌症或全基因組。",
           "Caron 1993：13/15 丟母源；Caron 2001：205 例，MYCN 單拷貝的小缺失偏母源（P = 0.0002），MYCN 擴增的大缺失親源隨機；Hogarty 2002：29 個非 MYCN 擴增的 1p36 LOH 中 13 母源對 16 父源，P = 0.58。Wilms：H19 由母源 allele 表現、IGF2 由父源 allele 表現；沒有 11p LOH 的腫瘤 69% 有其中一個或兩個基因雙等位表現（LOI）。這幾篇都只讀摘要。", "還在爭論",
           ("C-30", "C-31", "C-32", "C-34"))


def build(bk):
    bk.chapter("patterns", "癌症的共同規律", "")
    years_before(bk); trunk_drivers(bk); modes_map(bk); parallel_haps(bk); parent_controversy(bk)
    bk.chapter("cancers", "16 種癌症，一種一張圖", "")
    for key in ch_e_trees.ORDER:
        ch_e_trees.draw(bk, key)
