"""Act 6: how existing simulators build a truth tree and bulk data on it.

Added 2026-11-07. Source: research/simulation_pipeline_research/notes/09_HOW_SIMULATORS_ARE_BUILT.md (behaviour read
from code there). Public generators only; the local simulator is left out on purpose (user, 2026-11-07).
"""
from lib import S
from ch_c import edge, pile, tree_node


def small_tree(s, cx, top, kind="branch", r=11, gap=42, spread=34):
    a = (cx, top)
    if kind == "chain":
        b, c = (cx, top + gap), (cx, top + 2 * gap)
        edge(s, a, b); edge(s, b, c)
    else:
        b, c = (cx - spread, top + gap), (cx + spread, top + gap)
        edge(s, a, b); edge(s, a, c)
    for p, col in [(a, "c1"), (b, "c2"), (c, "c3")]:
        s.circle(*p, r, col, "cellline", 1.2)
    return a, b, c


def four_layers(bk):
    s = S("sim-1", 800, 470)
    layers = [("① 樹", "有幾個 clone、誰生誰"), ("② 突變", "每個 SNV 放在哪條邊上"),
              ("③ 比例", "每個 clone 占多少細胞"), ("④ read", "抽出每個位置的 read")]
    s.text(250, 28, "模擬：從上往下做", "h", "middle")
    s.text(660, 28, "建樹：從下往上推", "h", "middle")
    for i, (name, what) in enumerate(layers):
        y = 52 + i * 92
        s.rect(40, y, 420, 76, "panel", r=10)
        s.text(60, y + 32, name, "b")
        s.text(60, y + 56, what, "s")
        cx = 360
        if i == 0:
            small_tree(s, cx, y + 14, r=9, gap=44, spread=30)
        elif i == 1:
            a, b, c = small_tree(s, cx, y + 14, r=9, gap=44, spread=30)
            s.star(cx - 15, y + 36, 7); s.star(cx + 15, y + 36, 7)
        elif i == 2:
            for k, (f, col) in enumerate([(.3, "c1"), (.45, "c2"), (.25, "c3")]):
                x0 = 290 + sum([.3, .45, .25][:k]) * 140
                s.rect(x0, y + 28, 140 * f - 2, 22, col, r=3)
        else:
            pile(s, 334, y + 14, 8, 3, w=52, h=4, gap=2.5)
        if i < 3:
            s.arrow(250, y + 78, 250, y + 90, sw=2.5, head=7)
    s.rect(40, 420, 420, 40, "hl", r=8)
    s.text(250, 445, "同時寫出：真值（樹、比例）＋觀測（read 數）", "t", "middle")
    s.arrow(660, 400, 660, 70, sw=3)
    s.lines(690, 150, ["建樹軟體", "拿 read 數，", "猜回上面", "三層"], "t", "start", 24)
    bk.fig(s, "模擬器的四層：把建樹倒過來做", "所有能拿來測 bulk 建樹軟體的模擬器，都是同樣四層：先抽一棵樹，把突變放上去，決定每個 clone 的比例，最後抽出 read。因為答案是自己放的，所以可以拿來考建樹軟體。",
           "模擬得出的答案，只在「模擬器的假設」下是真的。假設和真實腫瘤差多少，考試就偏多少。",
           "這是從 PhyClone、Pairtree、CONIPHER、SISTEM、MACHINA、HeteroGenesis、SMC-Het 的程式或論文歸納出的共同骨架。", "確定", ("T-01", "T-03", "T-04", "S-01", "S-02", "S-03", "T-12"))


def tree_sources(bk):
    s = S("sim-2", 800, 330)
    panels = [("隨機規則", ["照一條數學規則抽"], ["PhyClone、Pairtree、", "CONIPHER"]),
              ("細胞生長", ["模擬細胞分裂、死亡，", "再整理出樹"], ["SISTEM、MACHINA"]),
              ("使用者給", ["自己寫好要哪一棵"], ["HeteroGenesis"]),
              ("人工設計", ["照真實腫瘤和文獻", "人工設計"], ["SMC-Het（51 棵）"])]
    for i, (name, how, tools) in enumerate(panels):
        cx = 105 + i * 197
        s.rect(cx - 90, 16, 180, 300, "panel", r=10)
        s.text(cx, 44, name, "b", "middle")
        if i == 0:
            s.rect(cx - 24, 64, 48, 48, "paper", "ink2", r=8)
            for k in range(3):
                s.circle(cx - 12 + k * 12, 88, 3.5, "ink")
            small_tree(s, cx, 136, r=9, gap=40, spread=28)
        elif i == 1:
            for k in range(7):
                s.cell(cx - 45 + (k % 4) * 30, 76 + (k // 4) * 26, 10, ["c1", "c1", "c2", "c2", "c1", "c3", "c3"][k])
            s.arrow(cx, 122, cx, 140, sw=2, head=6)
            small_tree(s, cx, 152, r=9, gap=36, spread=28)
        elif i == 2:
            s.rect(cx - 60, 66, 120, 56, "paper", "line2", r=6)
            s.text(cx, 88, "clone1, 0.2,", "n", "middle")
            s.text(cx, 108, "clone2, 0.8", "n", "middle")
            small_tree(s, cx, 140, "chain", r=9, gap=30)
        else:
            for k in range(3):
                small_tree(s, cx - 50 + k * 50, 72 + k * 4, "chain" if k == 1 else "branch", r=6, gap=26, spread=14)
            s.text(cx, 168, "依 PCAWG、文獻", "s", "middle")
        s.lines(cx, 228, how, "s", "middle", 18)
        s.lines(cx, 280, tools, "s", "middle", 18)
    bk.fig(s, "真值樹從哪裡來：四種做法", "模擬器的樹有四種來源：照數學規則隨機抽、模擬細胞生長後整理出樹、使用者自己給，或照真實腫瘤人工設計。",
           "只有「細胞生長」那種，樹的形狀來自生物機制（分裂、死亡、選擇）。其他做法的形狀來自數學規則或人的選擇。",
           "SISTEM、MACHINA 用 agent-based 生長；SMC-Het 的 51 棵樹中 25 棵依 PCAWG 人工建樹、16 棵依文獻、10 棵是一個乳癌的邊界案例。", "確定", ("T-01", "T-03", "T-04", "S-01", "S-02", "S-03", "T-12"))


def tree_shapes(bk):
    s = S("sim-3", 800, 360)
    s.text(400, 26, "不同的隨機規則，長出不同形狀的樹", "h", "middle")
    # Pairtree: extend the current branch with p = 0.75.
    cx = 130
    s.text(cx, 58, "Pairtree", "b", "middle")
    pts = [(cx, 84), (cx, 120), (cx, 156), (cx, 192), (cx + 40, 156)]
    for a, b in [(0, 1), (1, 2), (2, 3), (1, 4)]:
        edge(s, pts[a], pts[b])
    for p, col in zip(pts, ["c1", "c2", "c3", "c4", "c2"]):
        s.circle(*p, 10, col, "cellline", 1)
    s.lines(cx, 236, ["75% 機率接在前一個下面", "→ 偏直線（27% 是一條線）"], "s", "middle", 19)
    # CONIPHER: Yule-type binary split.
    cx = 400
    s.text(cx, 58, "CONIPHER", "b", "middle")
    a = (cx, 84)
    lv1 = [(cx - 60, 124), (cx + 60, 124)]
    lv2 = [(cx - 90, 168), (cx - 30, 168), (cx + 40, 168), (cx + 80, 168)]
    for p in lv1:
        edge(s, a, p)
    for k, p in enumerate(lv2):
        edge(s, lv1[k // 2], p)
    for p, col in zip([a] + lv1 + lv2, ["c1", "c2", "c3", "c4", "c2", "c3", "c4"]):
        s.circle(*p, 10, col, "cellline", 1)
    s.lines(cx, 236, ["每次一分為二，再剪掉葉子", "→ 幾乎都是二分岔（149/150）"], "s", "middle", 19)
    # PhyClone FS-CRP: the biggest cluster is always the root.
    cx = 670
    s.text(cx, 58, "PhyClone 測試程式", "b", "middle")
    a, b, c, d = (cx, 98), (cx - 40, 158), (cx + 40, 158), (cx + 40, 200)
    for p, q in [(a, b), (a, c), (c, d)]:
        edge(s, p, q)
    for p, r_, col in [(a, 24, "c1"), (b, 13, "c2"), (c, 16, "c3"), (d, 9, "c4")]:
        s.circle(*p, r_, col, "cellline", 1)
    s.lines(cx, 236, ["突變最多的那群一定是 root", "→ 父母的突變數 ≥ 孩子"], "s", "middle", 19)
    s.rect(40, 292, 720, 56, "panel", r=8)
    s.text(400, 316, "模擬器選的樹形，就是「真值樹長怎樣」的假設", "t", "middle")
    s.text(400, 338, "換一種規則，考試的難度就變了。沒有工具拿模擬樹和真實腫瘤的樹比過分布。", "s", "middle")
    bk.fig(s, "隨機樹的形狀，是模擬器偷偷做的假設", "三個常用的生成器，各自偏好不同的樹形：Pairtree 偏直線，CONIPHER 幾乎都是二分岔，PhyClone 的測試程式讓最大那群一定當 root。",
           "圓圈大小在右圖代表突變數。這些偏好來自程式規則，不是來自腫瘤生物學。",
           "Pairtree 576 棵中 153 棵（27%）是一條直線；CONIPHER 150 棵中 149 棵最多二分岔；PhyClone FS-CRP_Loss 100 棵全部 root 最大。這是本 repo 的實測（`notes/08`、`notes/02`）。Yule 式二分比 uniform 樹平衡（Aldous 2001）。", "確定", ("T-01", "T-03", "T-04", "S-06"))


def mutations_layer(bk):
    s = S("sim-4", 800, 330)
    s.text(200, 28, "突變放在邊上，孩子全部繼承", "h", "middle")
    root, A, B, C = (200, 60), (200, 130), (130, 220), (270, 220)
    s.circle(*root, 10, "normal", "cellline")
    edge(s, root, A, "c1", 5); edge(s, A, B, "c2", 4); edge(s, A, C, "c3", 4)
    s.star(214, 92, 8); s.star(214, 108, 8)
    s.star(158, 176, 8); s.star(250, 176, 8)
    for p, col, lab in [(A, "c1", "A"), (B, "c2", "B"), (C, "c3", "C")]:
        tree_node(s, *p, lab, col, 16)
    s.text(130, 262, "B 帶 3 顆星", "s", "middle"); s.text(270, 262, "C 帶 3 顆星", "s", "middle")
    s.text(200, 300, "每個 SNV 只出現一次（ISA）", "s", "middle")
    s.line(400, 16, 400, 316, "line", 1.5)
    s.text(600, 28, "有些模擬器再加 CN 事件", "h", "middle")
    rows = [("CONIPHER", "每個 SNV 位置各自抽 CN、WGD、突變消失"),
            ("SISTEM", "一段 5 Mb 一起改；落在 allele 0 或 1"),
            ("HeteroGenesis", "落在 A 或 B 份；可整條加倍、WGD"),
            ("PhyClone 測試", "每個 SNV 獨立抽 CN，不跟著 clone"),
            ("Pairtree、MACHINA", "沒有 CN 事件")]
    for k, (tool, how) in enumerate(rows):
        y = 70 + k * 46
        s.text(430, y, tool, "b")
        s.text(430, y + 20, how, "s")
    bk.fig(s, "第二層：把突變放到樹上", "每個突變放在一條邊上，下面的 clone 全部繼承。這就是 ISA 和 perfect phylogeny 在模擬裡的樣子。有些模擬器再加上拷貝數改變，甚至讓突變跟著 DNA 一起消失。",
           "「每個位置各自抽 CN」和「一整段一起改」差很多：真實的 CN 改變是一段一段發生的，同一段上的突變會一起受影響。",
           "有 segment 或 region 的是 SISTEM、HeteroGenesis、SMC-Het；CONIPHER 和 PhyClone 測試程式是每個位置獨立。有 haplotype 標籤的：SISTEM（allele 0／1）、HeteroGenesis（A／B）、SMC-Het（依 phase 分 read pool）。", "確定", ("T-01", "T-04", "S-01", "S-03", "T-12"))


def counts_layer(bk):
    s = S("sim-5", 800, 360)
    s.text(400, 26, "第三、四層：比例 → 期望 VAF → 抽 read", "h", "middle")
    steps = [(110, "clone 比例", "隨機抽（Dirichlet）"), (310, "CCF", "子樹比例加總"), (510, "期望 VAF", "purity × CCF ÷ 2"), (700, "read 數", "Binomial 抽樣")]
    for i, (cx, name, how) in enumerate(steps):
        s.rect(cx - 80, 50, 160, 64, "panel", r=10)
        s.text(cx, 78, name, "b", "middle")
        s.text(cx, 100, how, "s", "middle")
        if i < 3:
            s.arrow(cx + 82, 82, steps[i + 1][0] - 84, 82, sw=2.5, head=7)
    for k, (f, col) in enumerate([(.5, "c1"), (.3, "c2"), (.2, "c3")]):
        x0 = 40 + sum([.5, .3, .2][:k]) * 140
        s.rect(x0, 140, 140 * f - 2, 20, col, r=3)
    s.text(110, 182, "A 50%、B 30%、C 20%", "s", "middle")
    s.text(310, 150, "B 的 CCF", "s", "middle")
    s.text(310, 172, "= 50%（B ＋ 它的孩子）", "s", "middle")
    s.text(510, 150, "purity 80%", "s", "middle")
    s.text(510, 172, "→ VAF 20%", "s", "middle")
    for k, alt in enumerate([4, 6, 9]):
        pile(s, 616 + k * 58, 140, 15, round(alt / 2), w=40, h=3, gap=1.6)
        s.text(636 + k * 58, 228, f"{alt}/30", "n", "middle")
    s.text(700, 250, "同一個 20%，每次抽都不同", "s", "middle")
    s.rect(40, 276, 720, 70, "panel", r=8)
    s.text(400, 302, "大多數模擬器在這裡只輸出數字（每個 SNV 的 ref、alt 數），不產生真正的 read", "t", "middle")
    s.text(400, 328, "depth：固定（PhyClone、Pairtree）或 Poisson（CONIPHER、MACHINA、SISTEM）", "s", "middle")
    bk.fig(s, "從比例到 read 數", "模擬器先隨機決定每個 clone 的比例，加總成 CCF，算出期望 VAF，再像擲硬幣一樣抽出 read 數。同一個期望值，每次抽到的 read 數都不同，這就是 bulk 資料的雜訊。",
           "例子裡假設 B 是 C 的父母，所以 B 的 CCF = 30% + 20%。每疊 read 只畫 15 條示意，標的是 30 條中的數字。",
           "CONIPHER：depth ~ Poisson(coverage × 該位點 CN ÷ 平均 CN)，alt ~ Binomial(depth, VAF)。MACHINA：比例 < 0.1 的 clone 歸零，alt ~ Binomial(depth, 頻率 × purity ÷ 2)。SISTEM 的 alt 是四捨五入，沒有抽樣。", "確定", ("T-01", "T-03", "T-04", "S-01", "S-02"))


def read_layer(bk):
    s = S("sim-6", 800, 320)
    s.text(200, 28, "做法 1：直接抽數字", "h", "middle")
    s.text(600, 28, "做法 2：真的做出 read（BAM）", "h", "middle")
    s.line(400, 16, 400, 306, "line", 1.5)
    s.rect(100, 70, 200, 50, "panel", r=8); s.text(200, 100, "期望 VAF 20%", "b", "middle")
    s.arrow(200, 122, 200, 160, sw=2.5)
    s.text(212, 146, "Binomial 抽樣", "s")
    s.rect(100, 166, 200, 50, "paper", "line2", r=8); s.text(200, 196, "alt 6、ref 24", "n", "middle")
    s.lines(200, 250, ["快；直接給建樹軟體", "PhyClone、Pairtree、CONIPHER、MACHINA"], "s", "middle", 20)
    s.rect(440, 62, 150, 40, "panel", r=8); s.text(515, 87, "真實人的 BAM", "s", "middle")
    s.bar(620, 72, 120, "dad", h=10); s.bar(620, 92, 120, "mom", h=10)
    s.text(680, 120, "依 phase 分成兩份", "s", "middle")
    s.arrow(600, 128, 600, 150, sw=2, head=6)
    s.rect(470, 154, 260, 40, "panel", r=8); s.text(600, 179, "依比例下採樣，插入突變", "s", "middle")
    s.arrow(600, 196, 600, 216, sw=2, head=6)
    s.rect(470, 220, 260, 36, "paper", "line2", r=8); s.text(600, 243, "腫瘤 BAM → 再叫突變", "s", "middle")
    s.text(600, 286, "SMC-Het（BAMSurgeon）、HeteroGenesis", "s", "middle")
    bk.fig(s, "第四層的兩種做法", "大部分模擬器直接抽 read 數。少數會真的做出 read：把一個真實人的 BAM 依 phase 分開、依比例下採樣，再把突變插進 read 裡。後者更像真資料，但要再跑一次 variant calling。",
           "真的做 read，也只是 short read。本次查到的生成器都沒有 long read，也沒有輸出「同一條 read 上的兩個突變」。",
           "SMC-Het 以 GIAB HG002 的 300× Illumina BAM 為底，用 PhaseTools 定相後依 phase 和染色體切 read pool，下採樣後用 BAMSurgeon 插入突變。HeteroGenesis 為每個 clone 產生 FASTA，再用 w-Wessim 模擬 exome read。", "確定", ("T-12", "S-03", "S-04", "S-05"))


GENS = [("PhyClone 測試", "隨機（FS-CRP）", "ISA；CN 每 SNV 抽", "Dirichlet", "Binomial 數字", "多塊"),
        ("Pairtree", "隨機（偏直線）", "ISA；沒有 CN", "Dirichlet", "Binomial 數字", "多塊"),
        ("CONIPHER", "隨機（二分）", "CN、WGD、消失", "Dirichlet × purity", "Poisson＋Binomial", "多塊"),
        ("SISTEM", "細胞生長", "region CN；allele 0／1", "數細胞", "沒抽樣", "多塊"),
        ("MACHINA", "細胞生長＋遷移", "ISA；沒有 CN", "Dirichlet；<10% 歸零", "Poisson＋Binomial", "多病灶"),
        ("HeteroGenesis", "使用者給", "A／B 份；CNV、WGD", "使用者給", "做 read（exome）", "自訂"),
        ("SMC-Het", "人工設計 51 棵", "設計的 SNV、CN", "設計的", "做 read（BAM）", "一塊")]


def gen_table(bk):
    rh = 32
    s = S("sim-7", 800, 76 + rh * len(GENS) + 60)
    cols = [(24, "生成器"), (150, "① 樹"), (290, "② 突變"), (450, "③ 比例"), (590, "④ read"), (720, "樣本")]
    for x, h in cols:
        s.text(x, 34, h, "b")
    s.line(20, 46, 780, 46, "line2", 1.5)
    for i, row in enumerate(GENS):
        y = 72 + i * rh
        if i % 2 == 0:
            s.rect(20, y - 21, 760, rh, "panel", r=4)
        for (x, _), v in zip(cols, row):
            s.text(x, y, v, "b" if x == 24 else "s")
    yb = 76 + rh * len(GENS) + 20
    s.text(400, yb, "沒通過範圍測試：OncoSimulR、CHESS、MASCoTE、Treeomics、CloneSig、ClonalSim、MOBSTER、CNAqc、PhyloWGS", "s", "middle")
    s.text(400, yb + 22, "（沒有每個 SNV 的 read 數，或答案不是 clone tree，或沒有公開生成程式）", "s", "middle")
    bk.fig(s, "公開生成器一覽", "這張表把七個能測 bulk 建樹軟體的生成器，照四層並排。差別主要在第一層（樹從哪來）和第四層（只抽數字，還是真的做 read）。",
           "範圍測試的兩個條件：輸出能直接餵給 bulk 建樹軟體（每個 SNV 的 ref、alt 數，或能叫出這些數的 BAM），而且答案直接是一棵 clone tree。",
           "行為讀自各工具的程式（commit 記在 notes/09）。沒有一個生成器同時具備「隨機長出的樹」和「真的 read」：MACHINA 有隨機樹但只有數字；HeteroGenesis、SMC-Het 有 BAM 但樹要人給。", "確定",
           ("T-01", "T-03", "T-04", "S-01", "S-02", "S-03", "T-12"))


def sim_gaps(bk):
    s = S("sim-8", 800, 300)
    s.text(400, 28, "現有生成器還做不到的事", "h", "middle")
    gaps = [("long read", "全部是 short read 或只有數字"),
            ("同一條 read 上的兩個突變", "沒有一個在數字層輸出"),
            ("隨機樹 ＋ 真的 read", "沒有一個兩者都有"),
            ("樹形像真實腫瘤嗎", "沒有人拿模擬樹和真實樹比過分布"),
            ("一整段一起改的 CN", "一半的工具每個位置各自抽")]
    for k, (what, why) in enumerate(gaps):
        y = 64 + k * 44
        s.xmark(54, y - 5, 8, "mut", 3)
        s.text(80, y, what, "b")
        s.text(340, y, why, "t")
    bk.fig(s, "模擬器的缺口", "現有的公開生成器都沒有 long read，也沒有同一條 read 上的突變資訊。它們的樹形也沒有和真實腫瘤比過。",
           "這些缺口不代表現有工具不好；它們是為 short read、多塊樣本的研究設計的。",
           "缺口整理自 notes/09 §8。TNSim、CNAsim、tumorevo 在搜尋中看過但沒讀程式，不在判定範圍內。", "確定", ("T-03", "T-04", "S-01", "S-02", "S-03", "T-12"))


def build(bk):
    bk.chapter("sim", "模擬器怎麼建", "")
    four_layers(bk); tree_sources(bk); tree_shapes(bk); mutations_layer(bk)
    counts_layer(bk); read_layer(bk); gen_table(bk); sim_gaps(bk)
