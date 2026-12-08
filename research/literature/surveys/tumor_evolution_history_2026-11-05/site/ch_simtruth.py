"""Act 6, after "模擬器怎麼建": what answers public simulators write down, which ones papers score,
how they place SNVs, and how simulator papers argue they are "close to real".

Added 2026-12-01. Sources: research/simulation_pipeline_research/notes/10, 11, 12 (+ 12_sim_truth_survey/),
research/literature/surveys/sim_validation_methods_2026-11-18/, sim_standards_2026-11-19/, upstream/ code.
Facts and quotes: verify_ch_simtruth.md. Public simulators and papers only (user, 2026-11-07).
"""
from lib import S
from ch_c import edge, pile, tick


def mini_tree(s, cx, top, r=7, gap=26, spread=20, cols=("c1", "c2", "c3")):
    a, b, c = (cx, top), (cx - spread, top + gap), (cx + spread, top + gap)
    edge(s, a, b, sw=2); edge(s, a, c, sw=2)
    for p, col in zip((a, b, c), cols):
        s.circle(*p, r, col, "cellline", 1)


def hap_pair(s, x, y, w, stars1=(), stars2=(), gap=20, h=11):
    """Two homologous copies, hap1 on top and hap2 below; stars mark SNVs (fractions along the bar)."""
    s.bar(x, y, w, "hap1", h)
    s.bar(x, y + gap, w, "hap2", h)
    for f in stars1:
        s.star(x + f * w, y, 6)
    for f in stars2:
        s.star(x + f * w, y + gap, 6)


def cross(s, x, y, r=7):
    s.xmark(x, y, r, "mut", 3)


def half(s, x, y):
    s.circle(x, y, 8, None, "stdis", 2.5)
    s.path(f"M{x} {y - 8} A8 8 0 0 1 {x} {y + 8} Z", None, 0, "stdis")


# ---------------------------------------------------------------- chapter 1: answers and scoring

def answers_vs_scored(bk):
    s = S("st-1", 800, 470)
    s.text(110, 28, "一顆模擬腫瘤", "h", "middle")
    s.cluster(110, 120, 70, 62, lambda a, b: "c3" if a > .35 else ("c2" if b > .2 else "c1"), r=6)
    s.arrow(190, 120, 232, 120, sw=2.5)
    s.text(212, 104, "寫下", "s", "middle")
    s.text(390, 28, "模擬器寫下的答案", "h", "middle")
    s.text(680, 28, "評分用到嗎", "h", "middle")
    rows = ["樹：誰生誰", "每個 SNV 屬哪個 clone", "clone 比例（CCF）", "SNV 的基因組座標",
            "拷貝數（CN）", "SNV 落在哪一條", "每條 read 來自哪裡"]
    for i, name in enumerate(rows):
        y = 50 + i * 54
        used = i < 3
        s.rect(250, y, 300, 44, "panel" if used else "paper", None if used else "line2", r=8, dash=not used)
        ix = 278
        if i == 0:
            mini_tree(s, ix, y + 9, r=5, gap=22, spread=12)
        elif i == 1:
            for k, col in enumerate(["c1", "c1", "c2", "c3"]):
                s.star(ix - 15 + k * 10, y + 22, 5, "mut")
                s.circle(ix - 15 + k * 10, y + 34, 3, col)
        elif i == 2:
            for k, (f, col) in enumerate([(.5, "c1"), (.3, "c2"), (.2, "c3")]):
                s.rect(ix - 18 + sum([.5, .3, .2][:k]) * 38, y + 16, 38 * f - 1, 12, col, r=2)
        elif i == 3:
            s.bar(ix - 18, y + 22, 38, "panel3", 9); s.star(ix + 4, y + 22, 5)
        elif i == 4:
            s.bar(ix - 18, y + 16, 38, "panel3", 7); s.bar(ix - 18, y + 26, 38, "panel3", 7); s.bar(ix - 18, y + 36, 24, "panel3", 7)
        elif i == 5:
            s.bar(ix - 18, y + 16, 38, "hap1", 8); s.bar(ix - 18, y + 30, 38, "hap2", 8); s.star(ix, y + 16, 5)
        else:
            s.rect(ix - 20, y + 18, 40, 7, "panel3", r=2); s.star(ix - 6, y + 21.5, 4.5); s.star(ix + 8, y + 21.5, 4.5)
        s.text(310, y + 28, name, "b" if used else "t")
        if used:
            tick(s, 660, y + 22)
            s.text(680, y + 28, "幾乎都用", "s")
        else:
            s.line(640, y + 22, 664, y + 22, "line2", 2.5)
            s.text(680, y + 28, "多半沒用", "s")
    s.rect(40, 432, 720, 30, "hl", r=6)
    s.text(400, 452, "有寫下 ≠ 有考：下面四項多半只當方法的輸入，或根本沒被讀", "t", "middle")
    bk.fig(s, "答案寫了七種，評分幾乎只用三種", "模擬器知道每一件事：樹、每個 SNV 屬哪個 clone、比例、座標、拷貝數、落在哪一條、read 從哪來。可是建樹論文打分數時，幾乎只用前三項。",
           "「模擬器有輸出」不等於「論文有評估」。拷貝數和 purity 常常直接把真值餵給建樹軟體當輸入，所以它們沒有被考，反而被送分。",
           "整理自約 60 個方法和 benchmark（bulk、單細胞、CN、多模態各一組）的論文和程式。例：SMC-Het 的評分程式只讀樹、SNV→node、purity，不讀 CN 和 phase；CONIPHER 模擬器的染色體座標是模擬做完才貼上的標籤。", "確定",
           ("T-01", "T-03", "T-04", "T-12", "T-11"))


def metric_kinds(bk):
    s = S("st-2", 800, 430)
    s.text(400, 26, "四種評分方式，各看樹的一部分", "h", "middle")
    titles = [("① 分群對不對", "V-measure、ARI"), ("② 祖孫關係對不對", "AD F-score、ADM"),
              ("③ 樹差多遠", "RF、quartet、MLTED"), ("④ 比例差多少", "CCF 誤差、RMSE")]
    for i, (t, m) in enumerate(titles):
        cx = 105 + i * 197
        s.rect(cx - 92, 44, 184, 270, "panel", r=10)
        s.text(cx, 72, t, "b", "middle")
        s.text(cx, 94, m, "s", "middle")
        if i == 0:
            s.text(cx, 122, "答案", "s", "middle")
            for k, col in enumerate(["c1", "c1", "c1", "c2", "c2", "c3"]):
                s.circle(cx - 50 + k * 20, 142, 7, col, "cellline", 1)
            s.text(cx, 190, "軟體猜的", "s", "middle")
            for k, col in enumerate(["c1", "c1", "c2", "c2", "c2", "c3"]):
                s.circle(cx - 50 + k * 20, 210, 7, col, "cellline", 1)
            s.circle(cx - 10, 210, 12, None, "mut", 2)
            s.lines(cx, 256, ["一個 SNV 被分錯群"], "s", "middle")
        elif i == 1:
            for k, (a, b, ok) in enumerate([("A", "B", True), ("A", "C", True), ("B", "C", False)]):
                y = 132 + k * 42
                s.circle(cx - 46, y, 11, {"A": "c1", "B": "c2", "C": "c3"}[a], "cellline", 1)
                s.arrow(cx - 32, y, cx + 2, y, sw=2, head=6)
                s.circle(cx + 16, y, 11, {"A": "c1", "B": "c2", "C": "c3"}[b], "cellline", 1)
                if ok:
                    tick(s, cx + 52, y)
                else:
                    cross(s, cx + 52, y, 6)
            s.lines(cx, 270, ["每一對都問：", "X 是 Y 的祖先嗎？"], "s", "middle", 18)
        elif i == 2:
            a, b, c = (cx - 40, 128), (cx - 58, 170), (cx - 22, 170)
            edge(s, a, b); edge(s, a, c)
            d = (cx - 22, 210); edge(s, c, d)
            for p, col in zip((a, b, c, d), ("c1", "c2", "c3", "c4")):
                s.circle(*p, 8, col, "cellline", 1)
            a2, b2, c2, d2 = (cx + 40, 128), (cx + 22, 170), (cx + 58, 170), (cx + 22, 210)
            edge(s, a2, b2); edge(s, a2, c2); edge(s, b2, d2, "mut", 3)
            for p, col in zip((a2, b2, c2, d2), ("c1", "c2", "c3", "c4")):
                s.circle(*p, 8, col, "cellline", 1)
            s.text(cx - 40, 240, "答案", "s", "middle"); s.text(cx + 40, 240, "猜的", "s", "middle")
            s.lines(cx, 270, ["數兩棵樹不同的", "邊或子樹"], "s", "middle", 18)
        else:
            for k, (tv, gv, col) in enumerate([(.6, .55, "c1"), (.3, .38, "c2"), (.1, .07, "c3")]):
                y = 128 + k * 40
                s.rect(cx - 70, y, 140 * tv, 12, col, r=2)
                s.rect(cx - 70, y + 15, 140 * gv, 12, col, "ink2", r=2, op=.45)
            s.text(cx - 70, 255, "實心：答案", "s")
            s.text(cx - 70, 276, "淡色：猜的", "s")
    s.rect(40, 330, 720, 88, "paper", "line2", r=8, dash=True)
    s.text(400, 358, "「整棵樹完全對」的比例：很少論文報", "b", "middle")
    s.text(400, 384, "「clone 數對不對」：bulk 方法中只有 PhyloWGS、PICTograph、TUSV-ext、DeCiFer 報", "s", "middle")
    s.text(400, 406, "前三種都可以很高分，樹卻還有一條邊接錯", "s", "middle")
    bk.fig(s, "四種評分方式", "建樹論文的分數分四類：分群對不對、每一對突變的祖孫關係對不對、兩棵樹差幾條邊、比例差多少。每一類只看樹的一部分。",
           "分數高不等於樹對。一群 SNV 被拆成兩群，大部分「同群」和「祖孫」的配對仍然判對，pair 層分數還是很高（推論，示意）。",
           "PhyClone 2025 用 V-measure、AD F-score、LPR、RRE，沒有 clone 數或整棵樹完全正確的指標。SCITE 數「接錯 parent 的節點數」，只報平均。SMC-Het 的 sc3 用 ancestor–descendant 等矩陣打分。MEDICC2 用 GRF、RF、Quartet distance。", "確定",
           ("T-01", "T-11", "T-12", "SCITE16"))


MATRIX = [("Bulk", [("PhyClone", "●●●○––"), ("Pairtree", "●●●○○–"), ("CONIPHER", "●●●○○–"), ("SMC-Het", "●●●○○○")]),
          ("單細胞", [("SCITE", "●●––––"), ("OncoNEM", "●●––––")]),
          ("CN", [("MEDICC2", "●–––○–"), ("Pharming", "●●○●●–"), ("SISTEM", "●●–○○○")]),
          ("多模態", [("PhylEx", "●●○○–○"), ("BitPhylogeny", "●●○––●")])]


def method_matrix(bk):
    rh = 30
    n = sum(len(r) for _, r in MATRIX)
    s = S("st-3", 800, 120 + rh * n + 16 * len(MATRIX) + 96)
    cols = ["樹", "誰屬哪群", "比例", "CN", "哪一條", "read 來源"]
    xs = [300 + k * 82 for k in range(6)]
    for x, c in zip(xs, cols):
        s.text(x, 40, c, "b", "middle")
    s.line(30, 54, 770, 54, "line2", 1.5)
    y = 44
    for group, rows in MATRIX:
        y += 16
        for j, (name, marks) in enumerate(rows):
            y += rh
            if j == 0:
                s.text(40, y, group, "b", color="mute")
            s.text(130, y, name, "t")
            for x, m in zip(xs, marks):
                if m == "●":
                    s.circle(x, y - 5, 8, "c1")
                elif m == "○":
                    s.circle(x, y - 5, 7, None, "c1", 2)
                else:
                    s.line(x - 6, y - 5, x + 6, y - 5, "line2", 2)
    y += 20
    s.line(30, y, 770, y, "line", 1.5)
    y += 28
    s.text(40, y, "Long read", "b", color="mute")
    s.text(130, y, "B04、B10（肺癌 long read）", "t")
    s.rect(455, y - 20, 270, 28, "paper", "line2", r=6, dash=True)
    s.text(590, y, "沒有模擬，沒有已知的樹", "s", "middle")
    y += 44
    s.circle(60, y - 5, 8, "c1"); s.text(76, y, "有輸出，評分用到", "s")
    s.circle(260, y - 5, 7, None, "c1", 2); s.text(276, y, "有輸出，評分沒用", "s")
    s.line(454, y - 5, 466, y - 5, "line2", 2); s.text(476, y, "沒有輸出", "s")
    bk.fig(s, "12 個來源：模擬器輸出什麼、評分用什麼", "這張表把 bulk、單細胞、CN、多模態四類建樹方法排在一起。左邊三欄幾乎都是實心；右邊三欄多半是空心或沒有。Long read 的兩篇實證研究沒有模擬，也就沒有已知的樹。",
           "「誰屬哪群」在 bulk 方法是 SNV 屬哪個 clone，在單細胞方法常是細胞屬哪個 clone。Pharming 那顆「哪一條」實心，評的是拷貝數的 haplotype，不是 SNV 落在哪一條。",
           "Pairtree 的 576 份模擬資料沒有 CN 事件（C=0）。SMC-Het 的 read 是用真實 GIAB 300× read 依 phase 切開再分配，所以知道每條 read 屬哪個 phase pool，但評分不讀。B10 用 long read 直接排出 92 對 SNV 的先後，拿來檢查 PyClone 分群，不是模擬真值。", "確定",
           ("T-01", "T-03", "T-04", "T-12", "SCITE16", "ONCONEM16", "T-11", "M04", "S-01", "M06", "M08", "B04", "B10"))


def phase_truth(bk):
    s = S("st-4", 800, 360)
    s.text(200, 28, "有寫下「落在哪一條」的模擬器", "h", "middle")
    rows = [("Pairtree（pearsim）", "ssm_phases"), ("SISTEM", "allele 0／1"), ("HeteroGenesis", "VCF 的 PH 欄"),
            ("SMC-Het", "依 phase 切 read"), ("CellCoal", "true_hap"), ("CONIPHER 模擬器", "一律放在 A 份")]
    for i, (tool, how) in enumerate(rows):
        y = 64 + i * 44
        hap_pair(s, 34, y - 4, 60, (.5,) if i != 4 else (.3,), () if i % 2 == 0 or i == 5 else (.7,), gap=14, h=8)
        s.text(110, y, tool, "b")
        s.text(110, y + 18, how, "s")
    s.line(400, 16, 400, 330, "line", 1.5)
    s.text(600, 28, "評分用到它的指標", "h", "middle")
    s.rect(440, 60, 320, 120, "paper", "line2", r=10, dash=True)
    cross(s, 600, 96, 12)
    s.text(600, 140, "評「SNV 在哪一條」：沒找到", "b", "middle")
    s.text(600, 164, "（約 60 個方法和 benchmark）", "s", "middle")
    s.rect(440, 200, 320, 96, "panel", r=10)
    s.text(600, 228, "只有拷貝數的 haplotype 被評", "b", "middle")
    s.text(600, 252, "Pharming：CNA tree recall", "s", "middle")
    s.text(600, 274, "CNETML：祖先狀態", "s", "middle")
    s.text(400, 352, "HP1／HP2、allele 0／1、A／B 都只是兩份的組名，不代表爸爸或媽媽", "s", "middle")
    bk.fig(s, "「落在哪一條」：有寫下，沒有考", "不少模擬器記得每個 SNV 放在兩份中的哪一份。可是在查過的約 60 個方法和 benchmark 裡，沒有一個拿這項答案來評一棵樹。",
           "「沒找到」只限查過的範圍：論文主文、部分補充資料、公開程式。很多補充資料沒讀，所以不能寫成「沒有人做過」。",
           "pearsim 先為每顆腫瘤抽一個兩份的比例（Dirichlet(5,5)），再讓每個 SNV 照這個比例選一份；但算 read 數時固定用 0.5。CONIPHER 的 TRACERx 模擬器只在 A 份記錄突變拷貝。CellCoal 能輸出 maternal／paternal haplotype，但用它的 CellPhy、ScisTree2 只評 unphased genotype 和樹形。", "還不知道",
           ("T-03", "T-04", "S-01", "S-03", "T-12", "M04"))


def read_truth(bk):
    s = S("st-5", 800, 380)
    s.text(200, 28, "模擬：一條 read 來自哪個 clone", "h", "middle")
    s.text(600, 28, "真實 long read：能排先後的一對", "h", "middle")
    s.line(400, 16, 400, 366, "line", 1.5)
    s.text(200, 60, "BitPhylogeny：每條 read 是 8 個位點的 0／1", "s", "middle")
    pats = [("11000000", "c1"), ("11100000", "c2"), ("11010000", "c3")]
    for i, (p, col) in enumerate(pats):
        y = 92 + i * 48
        s.rect(50, y - 10, 200, 20, "panel3", r=4)
        for k, ch in enumerate(p):
            x = 62 + k * 25
            if ch == "1":
                s.star(x, y, 6)
            else:
                s.circle(x, y, 3, "paper")
        s.arrow(258, y, 300, y, sw=2, head=6)
        s.circle(322, y, 12, col, "cellline", 1.2)
    s.lines(200, 252, ["答案：每條 read → 一個 clone", "評分：V-measure、樹距離"], "s", "middle", 20)
    s.rect(40, 300, 320, 56, "paper", "line2", r=8, dash=True)
    s.lines(200, 322, ["沒有 haplotype、拷貝數、深度"], "s", "middle")
    s.text(200, 344, "（這是 methylation 或單細胞的 pattern）", "s", "middle")
    s.bar(450, 90, 300, "hap1", 12)
    s.rect(500, 112, 200, 10, "panel3", r=3)
    s.star(540, 117, 7); s.star(660, 117, 7)
    s.text(540, 146, "SNV 1", "s", "middle"); s.text(660, 146, "SNV 2", "s", "middle")
    s.lines(600, 184, ["兩個突變同在一條 read 上", "→ 一個是另一個的祖先"], "t", "middle", 22)
    s.rect(440, 236, 320, 70, "panel", r=8)
    s.text(600, 262, "B10：92 對 SNV 用 long read 排出先後", "s", "middle")
    s.text(600, 286, "拿來檢查 bulk 分群，不是真值", "s", "middle")
    s.text(600, 336, "查過的 11 個多模態、long read 來源，沒有一個", "s", "middle")
    s.text(600, 358, "用「read 在哪一條」的真值評一棵 clone tree", "s", "middle")
    bk.fig(s, "read 層的答案：誰在用", "只有少數模擬器把「一條 read 來自哪個 clone」當答案，例如 BitPhylogeny。真實的 long read 研究沒有模擬的樹，而是用同一條 read 上的兩個突變排先後，再拿來檢查分群。",
           "兩個突變同在一條 read 上，只能說它們在同一個細胞譜系裡；沒同在一條 read 上，不代表在不同 clone（read 可能剛好沒蓋到）。",
           "Qi 2019：\"If two mutations are observed together on a long read, then one mutation is ancestral to the other.\" B10 圖說：92 對 SNV 由 long read 直接排出先後，其中 61 對在 PyClone 結果裡屬同一群。B04 的全文和補充資料都沒有模擬。", "確定",
           ("M08", "T81", "B10", "B04"))


# ---------------------------------------------------------------- chapter 2: is it like a real tumor

def coordinates(bk):
    s = S("sr-1", 800, 400)
    s.text(400, 26, "SNV 座標的四種給法", "h", "middle")
    panels = [("依長度選染色體，再均勻放", "SISTEM、HeteroGenesis", [.12, .35, .58, .86]),
              ("使用者給清單（BED、VCF）", "BAMSurgeon、SomatoSim", [.2, .25, .7]),
              ("依序列環境、signature 加權", "SMC-Het、NEAT", [.15, .22, .28, .62, .8]),
              ("使用者指定高密度區", "TNSim；MosaicSim 的 kataegis", [.1, .52, .55, .58, .61, .9])]
    for i, (how, tools, pos) in enumerate(panels):
        col, row = i % 2, i // 2
        x0, y0 = 40 + col * 370, 50 + row * 130
        s.rect(x0, y0, 350, 116, "panel", r=10)
        s.text(x0 + 175, y0 + 26, how, "b", "middle")
        if i == 0:
            for k, w in enumerate([300, 220, 130]):
                s.bar(x0 + 25, y0 + 48 + k * 16, w, "panel3", 9)
            for f, k in [(.3, 0), (.8, 0), (.5, 1), (.6, 2)]:
                s.star(x0 + 25 + f * [300, 220, 130][k], y0 + 48 + k * 16, 6)
        else:
            s.bar(x0 + 25, y0 + 62, 300, "panel3", 12)
            if i == 1:
                s.rect(x0 + 25 + .2 * 300 - 8, y0 + 46, 40, 32, None, "ink2", r=3, dash=True)
                s.rect(x0 + 25 + .7 * 300 - 8, y0 + 46, 16, 32, None, "ink2", r=3, dash=True)
            if i == 2:
                s.rect(x0 + 25 + .12 * 300, y0 + 55, 60, 14, "hl", r=3, op=.9)
            if i == 3:
                s.rect(x0 + 25 + .49 * 300, y0 + 50, 42, 24, None, "mut", r=4)
            for f in pos:
                s.star(x0 + 25 + f * 300, y0 + 62, 6)
        s.text(x0 + 175, y0 + 104, tools, "s", "middle")
    s.rect(40, 316, 720, 72, "paper", "line2", r=8, dash=True)
    s.text(400, 342, "另一種：座標只是標籤。模擬做完才貼上 CHR、POS，沒有步驟會讀它", "t", "middle")
    s.text(400, 366, "CONIPHER 模擬器、ClonalSim、CloneSig", "s", "middle")
    bk.fig(s, "SNV 座標從哪裡來", "模擬器給座標只有四種做法：依染色體長度均勻放、照使用者的清單、依序列環境加權、或在指定的一小段放很密。還有很多模擬器的座標只是事後貼上的標籤。",
           "座標只有在下游有人讀時才有用：同一段的 SNV 一起改拷貝數、phase block、同一條 read 上的共現。座標是標籤的模擬器，位置和其他答案沒有關係。",
           "座標會影響拷貝數或 haplotype 的 clone-tree 模擬器，只有 SISTEM、HeteroGenesis、SMC-Het、TNSim 等少數。MosaicSim 的 kataegis 在一份拷貝的一段區間內改 C，但沒有距離參數，每個 C 以 0.8 機率突變，比真實資料密很多。", "確定",
           ("S-01", "S-03", "S-05", "T-12", "T-04"))


HAP_ROWS = [("SISTEM、HeteroGenesis", "依份數抽一份；兩份時約一半", (.25, .7), (.45,), "ok"),
            ("SMC-Het", "每個 node、每條染色體剛好一半", (.2, .65), (.4, .85), "ok"),
            ("Pairtree（pearsim）", "每顆腫瘤先抽比例，再各自抽", (.2, .45, .8), (.6,), "ok"),
            ("CONIPHER 模擬器", "一律記在 A 份", (.2, .45, .75), (), "dis"),
            ("TNSim", "預設 1/3 的 SNV 兩份同時突變", (.3, .7), (.3, .7), "bad")]


def which_copy(bk):
    s = S("sr-2", 800, 400)
    s.text(400, 26, "SNV 落在哪一份：各模擬器的規則", "h", "middle")
    for i, (tool, rule, h1, h2, mark) in enumerate(HAP_ROWS):
        y = 62 + i * 54
        hap_pair(s, 40, y - 6, 140, h1, h2, gap=16, h=9)
        s.text(206, y, tool, "b")
        s.text(206, y + 20, rule, "s")
        if mark == "ok":
            tick(s, 600, y + 4)
            s.text(620, y + 9, "兩份機會相等", "s")
        elif mark == "dis":
            half(s, 600, y + 4)
            s.text(620, y + 9, "沒有隨機", "s")
        else:
            cross(s, 600, y + 4, 7)
            s.text(620, y + 9, "不符一般機制", "s")
    s.rect(40, 334, 720, 56, "panel", r=8)
    s.text(400, 358, "共同點：SNV 彼此獨立，都沒有「一串突變擠在同一條」的 cis 成簇", "t", "middle")
    s.text(400, 380, "真實的 kataegis 多數落在同一條親代染色體上（圖 {events:4}）", "s", "middle")
    bk.fig(s, "落在哪一份：幾乎都是擲硬幣", "大部分模擬器讓每個 SNV 獨立地、機會相等地落在兩份之一。少數例外：CONIPHER 的模擬器只記在 A 份；TNSim 預設讓三分之一的 SNV 兩份同時突變。",
           "兩份同時在同一個位置突變，一般要靠第二次事件（例如 LOH）；一次事件同時改兩份，不符合一般機制（推論）。四個用座標的工具都不分爸爸媽媽，也沒有模擬 X 染色體的差異。",
           "這些規則都沒有在原論文給生物依據，也沒有拿真實腫瘤驗證。SMC-Het 用同一個公式算兩份的 SNV 數，所以兩份數量相等；TNSim 的程式常數 BB_RATE = 0.33333。真實資料的 cis 證據：21 個乳癌中 13 個有 kataegis，microcluster 內多數在同一條親代染色體上。", "確定",
           ("S-01", "S-03", "T-12", "T-03", "T-04", "TNSIM18", "E4-02"))


GRID_ROWS = ["樹怎麼來", "天擇（driver）", "突變率的區域差異", "落在哪一份", "爸爸媽媽、chrX", "CN 和 SNV 的先後"]
GRID = {"SISTEM": "✓✓✗◐–◐", "HeteroGenesis": "◐–✗◐✗✓", "SMC-Het": "◐–◐◐–◐", "TNSim": "◐–◐✗–✗"}
GRID_NOTE = {"SISTEM": "細胞生長長出樹", "HeteroGenesis": "使用者給樹", "SMC-Het": "人工設計 51 棵", "TNSim": "使用者一層層串"}


def hypotheses_grid(bk):
    s = S("sr-3", 800, 420)
    xs = [290, 420, 550, 680]
    tools = list(GRID)
    for x, t in zip(xs, tools):
        s.text(x, 34, t, "b", "middle")
        s.text(x, 54, GRID_NOTE[t], "s", "middle")
    s.line(30, 66, 770, 66, "line2", 1.5)
    for r, name in enumerate(GRID_ROWS):
        y = 98 + r * 44
        if r % 2 == 0:
            s.rect(30, y - 24, 740, 44, "panel", r=4)
        s.text(44, y + 4, name, "t")
        for x, t in zip(xs, tools):
            m = GRID[t][r]
            if m == "✓":
                tick(s, x, y)
            elif m == "✗":
                cross(s, x, y, 7)
            elif m == "◐":
                half(s, x, y)
            else:
                s.line(x - 7, y, x + 7, y, "line2", 2)
    yl = 388
    tick(s, 60, yl - 4); s.text(76, yl, "符合", "s")
    half(s, 160, yl - 4); s.text(176, yl, "部分符合", "s")
    cross(s, 290, yl - 4, 6); s.text(306, yl, "不符合", "s")
    s.line(400, yl - 4, 414, yl - 4, "line2", 2); s.text(424, yl, "不涉及", "s")
    bk.fig(s, "四個用座標的模擬器，對照演化假說", "把會用座標的四個模擬器，逐條對照腫瘤演化的假說。只有 SISTEM 用細胞生長和天擇長出樹；其他三個的樹由人給。四個都假設兩份機會相等，都不分爸爸媽媽。",
           "「符合」只表示機制方向對，不表示參數像真實腫瘤。例如 SISTEM 的突變率全程固定，作者自己寫 \"SISTEM uses constant mutation rates across lineages\"。",
           "最接近生物的是 CN 和 SNV 的先後：SISTEM、HeteroGenesis、SMC-Het 都會讓 gain 之前的 SNV 一起被複製，CN loss 會帶走 SNV。SMC-Het 的位置依 trinucleotide signature 和 replication timing 抽；SISTEM、HeteroGenesis 是均勻抽。TNSim 的 LOH 只作用在單一鹼基。", "確定",
           ("S-01", "S-03", "T-12", "TNSIM18"))


def params_vs_tumor(bk):
    s = S("sr-4", 800, 410)
    s.text(400, 26, "三個參數：模擬器怎麼給", "h", "middle")
    heads = [("clone 比例", "多半隨機抽（Dirichlet）"), ("truncal 比例", "固定值，或從病人表抽"), ("枝長（每條邊的 SNV 數）", "多半隨機切或人給")]
    for i, (h, sub) in enumerate(heads):
        cx = 135 + i * 265
        s.rect(cx - 122, 44, 244, 280, "panel", r=10)
        s.text(cx, 72, h, "b", "middle")
        s.text(cx, 94, sub, "s", "middle")
        if i == 0:
            for k, parts in enumerate([[.8, .15, .05], [.4, .35, .25], [.6, .38, .02]]):
                x = cx - 90
                for f, col in zip(parts, ["c1", "c2", "c3"]):
                    s.rect(x, 116 + k * 30, 180 * f - 1, 20, col, r=2)
                    x += 180 * f
            s.text(cx, 228, "每次抽都不同", "s", "middle")
            s.lines(cx, 260, ["MACHINA：< 10% 的歸零", "SISTEM：< 5% 的刪掉"], "s", "middle", 20)
        elif i == 1:
            for k, (tl, lab) in enumerate([(70, "預設 50%"), (40, "從病人表抽")]):
                x = cx - 60 + k * 120
                s.line(x, 116, x, 116 + tl, "c1", 7)
                s.line(x, 116 + tl, x - 22, 196, "c2", 4)
                s.line(x, 116 + tl, x + 22, 196, "c3", 4)
                s.text(x, 218, lab, "s", "middle")
            s.lines(cx, 256, ["CONIPHER：抽 TRACERx", "病人的值（只取 < 0.90）"], "s", "middle", 20)
        else:
            for k, (l1, l2) in enumerate([(30, 70), (60, 20)]):
                x = cx - 50 + k * 100
                s.line(x, 116, x, 146, "c1", 6)
                s.line(x, 146, x - 24, 146 + l1, "c2", 4)
                s.line(x, 146, x + 24, 146 + l2, "c3", 4)
            s.lines(cx, 256, ["SISTEM：突變率全程固定", "SMC-Het：人設計的 SNV 數"], "s", "middle", 20)
    s.rect(40, 336, 720, 62, "paper", "line2", r=8, dash=True)
    s.text(400, 360, "真實腫瘤：小 clone 測不到、clone 會消失、每個 clone 有一條低頻尾巴", "t", "middle")
    s.text(400, 384, "在查過的範圍內，沒找到能支持 Dirichlet 比例分布的真實資料", "s", "middle")
    bk.fig(s, "clone 比例、truncal 比例、枝長", "這三個數字決定一棵模擬樹的「長相」。模擬器多半隨機抽，或從病人的摘要表抽，或由人設計；很少由演化機制產生。",
           "從病人表抽參數，只證明「數值在真實範圍內」，不證明參數之間的關係保留了。CONIPHER 的模擬器各參數多半分開抽，只有 gain、loss 成對抽。圖中的長短是示意。",
           "Pairtree 用 Dirichlet(α=0.1)，理由是可解析性，不是擬合真實。MOBSTER：每個 clone 有 1/f 的中性低頻尾巴，要夠深才看得到；大部分模擬器沒有這條尾巴。SMC-Het 從真實腫瘤只取 5 類摘要參數：purity、subclone 數與 CCF、CNA 數、每群 SNV 數、signature 比例。", "還在爭論",
           ("T-03", "T-04", "S-01", "S-02", "T-12", "E1-09"))


WAYS = [("參數從病人抽", "CONIPHER、SMC-Het", "數值在真實範圍", "輸出像真實"),
        ("用真實 read 當底", "BAMSurgeon、SMC-Het", "read 的錯誤像真實", "突變怎麼放"),
        ("摘要統計並排看", "HeteroGenesis、MosaicSim", "某幾個數字接近", "差多少算像"),
        ("後驗預測區間", "Williams 2018", "能產生相容的 VAF", "模型是唯一解"),
        ("方法行為一致", "SMC-Het（PD4120）", "結論能轉到真實", "樹形像真實")]


def proof_ways(bk):
    s = S("sr-5", 800, 400)
    s.text(150, 28, "做法", "h", "middle")
    s.text(520, 28, "能證明", "h", "middle")
    s.text(690, 28, "不能證明", "h", "middle")
    s.line(30, 42, 770, 42, "line2", 1.5)
    for i, (way, who, can, cannot) in enumerate(WAYS):
        y = 74 + i * 62
        if i % 2 == 0:
            s.rect(30, y - 26, 740, 60, "panel", r=6)
        ix = 54
        if i == 0:
            s.person(ix, y - 20, 34, "panel3")
        elif i == 1:
            for k in range(3):
                s.rect(ix - 16, y - 16 + k * 9, 32, 5, "panel3", r=2)
        elif i == 2:
            s.rect(ix - 18, y + 4, 10, 10, "c1"); s.rect(ix - 6, y - 4, 10, 18, "c1"); s.rect(ix + 6, y - 12, 10, 26, "c1")
        elif i == 3:
            s.rect(ix - 18, y - 10, 36, 22, "hl", r=4)
            s.path(f"M{ix - 18} {y + 8} Q{ix} {y - 22} {ix + 18} {y + 8}", "mut", 2)
        else:
            s.circle(ix - 9, y, 8, "c2", "cellline"); s.circle(ix + 9, y, 8, "normal", "cellline")
        s.text(84, y - 2, way, "b")
        s.text(84, y + 20, who, "s")
        tick(s, 420, y); s.text(436, y + 5, can, "s")
        cross(s, 608, y, 6); s.text(622, y + 5, cannot, "s")
    s.text(400, 388, "多數模擬器沒有比輸出，「真實」主要來自輸入", "t", "middle")
    bk.fig(s, "模擬器怎麼證明自己「接近真實」", "已發表的腫瘤模擬器，證明自己接近真實只有幾種做法：參數從病人抽、用真實 read 當底、把幾個摘要數字並排看、用後驗預測區間、看方法在模擬和真實上是否表現一致。",
           "每種做法只證明一層。沒有一種直接比「模擬的樹」和「真實的樹」；有比輸出的，也多半只看圖，沒有事先定「差多少算一樣」。",
           "HeteroGenesis 只比 read 層：on／near target 79.7%、mode coverage 28×，和真實 exome 相近。Williams 2018 把 500 個後驗樣本模擬的 VAF 直方圖疊在真實資料上，畫 95% 區間。Lai 2024 回顧腫瘤模擬方法，建議的第一條是 \"Standardize Simulation Methods\"：領域還需要公認的模擬 protocol。", "確定",
           ("T-04", "T-12", "S-04", "S-05", "S-03", "E1-04", "LAI24"))


def smchet_side_by_side(bk):
    s = S("sr-6", 800, 430)
    s.text(400, 26, "SMC-Het：五顆模擬腫瘤和一顆真實腫瘤，走同一條流程", "h", "middle")
    for k in range(5):
        cx = 60 + k * 62
        s.cluster(cx, 80, 26, 24, lambda a, b, k=k: ["c1", "c2", "c3"][(k + (a > 0) + (b > 0)) % 3], r=4)
    s.text(184, 124, "模擬（依已發表的樹設計）", "s", "middle")
    s.cluster(470, 80, 30, 26, lambda a, b: "c2" if a > .2 else "c1", r=4)
    s.text(470, 124, "PD4120（真實，188×）", "s", "middle")
    s.rect(560, 58, 200, 46, "paper", "line2", r=8, dash=True)
    s.lines(660, 76, ["參考答案是全深度的", "consensus 重建，不是真值"], "s", "middle", 18)
    s.arrow(320, 140, 320, 166, sw=2.5)
    steps = ["降深度 8–128×", "4 種 SNV caller", "2 種重建方法", "同一套評分"]
    for k, st in enumerate(steps):
        x = 60 + k * 180
        s.rect(x, 172, 160, 40, "panel", r=8)
        s.text(x + 80, 197, st, "s", "middle")
        if k < 3:
            s.arrow(x + 162, 192, x + 178, 192, sw=2, head=6)
    s.text(400, 250, "比的是「趨勢方向」一不一致", "b", "middle")
    res = [("深度每加倍，分數約 +0.1", "模擬、真實都有", True),
           ("DPClust 在 SC1 勝、PhyloWGS 在 SC2 勝", "真實腫瘤也一樣", True),
           ("MutationSeq", "在真實腫瘤上好很多", False)]
    for k, (a, b, ok) in enumerate(res):
        y = 288 + k * 40
        if ok:
            tick(s, 70, y - 4)
        else:
            cross(s, 70, y - 4, 7)
        s.text(96, y, a, "t")
        s.text(500, y, b, "s")
    s.rect(40, 404, 720, 2, "line", r=0)
    s.text(400, 424, "能證明：方法的行為趨勢能從模擬轉到真實。不能證明：模擬的樹或過程像真實腫瘤。", "s", "middle")
    bk.fig(s, "最接近「模擬對真實」的先例", "SMC-Het 把五顆模擬腫瘤和一顆真實高深度腫瘤一起降深度、跑同一批工具，再看兩邊的趨勢方向是否相同。大部分相同，也有一個工具明顯不同。",
           "真實端只有一顆腫瘤，參考答案本身也是重建出來的。「方向一致」是看 GLM 估出的因子效果，不是正式的一致性檢定。",
           "原文：\"each additional doubling in read-depth increasing reconstruction score by about 0.1\"；\"MutationSeq performed much better on with the real tumor than with simulated tumors\"。作者選模擬的理由：單細胞 \"has pervasive errors\"，也沒有能配任意樹形的單細胞資料。", "確定",
           ("S-04", "T-12"))


def same_data(bk):
    s = S("sr-7", 800, 400)
    s.text(400, 26, "兩種不同的演化，可以產生相似的資料", "h", "middle")
    s.text(160, 62, "中性生長", "b", "middle")
    s.fish(40, 76, 240, 90, ("c1", [(0, .1), (1, 1)], []))
    s.text(160, 186, "沒有 clone 長得比較快", "s", "middle")
    s.text(160, 222, "有天擇的 subclone", "b", "middle")
    s.fish(40, 236, 240, 90, ("c1", [(0, .1), (1, 1)], [("c2", [(0, 0), (.3, .02), (1, .45)], [])]))
    s.text(160, 346, "有一群長得比較快", "s", "middle")
    for y in (121, 281):
        s.arrow(296, y, 356, y, sw=2.5)
        s.text(326, y - 10, "定序", "s", "middle")
    for k, y0 in enumerate((76, 236)):
        hs = [80, 50, 34, 26, 20, 16, 14, 12] if k == 0 else [78, 52, 34, 26, 22, 18, 13, 12]
        for j, hh in enumerate(hs):
            s.rect(372 + j * 18, y0 + 90 - hh, 14, hh, "panel3", r=1)
        s.path(f"M372 {y0 + 6} Q400 {y0 + 74} 516 {y0 + 78}", "mut", 2)
    s.text(450, 362, "VAF 直方圖幾乎一樣", "s", "middle")
    s.text(450, 216, "≈", "big", "middle")
    s.rect(560, 190, 220, 136, "panel", r=10)
    s.lines(670, 216, ["R² > 0.98 的 1/f 曲線", "既非必要、也非充分", "", "53.5% 有天擇的模擬", "被判成中性"], "s", "middle", 20)
    s.text(400, 392, "資料像真實，不能反推「模擬的演化過程對」；樹也一樣（圖 {seeing:9}）", "t", "middle")
    bk.fig(s, "資料像，不代表演化對", "兩種不同的演化，可以給出幾乎一樣的 VAF 直方圖。所以「模擬資料和真實資料很像」，只說明模擬器能產生相容的資料，不說明它的演化過程或樹是對的。",
           "Williams 2018 的後驗預測圖也有同樣的限制：模型能落在 95% 區間內，不代表只有這個模型能做到。CHESS 的模擬顯示，只靠空間上的隨機漂移，punch 取樣也能出現一群看起來像 subclone 的突變。",
           "Tarabichi 2018 用 1,919 個中性和 1,919 個非中性模擬檢驗中性檢定：AUC 0.42，非中性腫瘤有 53.5% 被判成中性，並指出 \"R2 > 0.98 for M(f)∝1f is neither a necessary nor a sufficient property\"。左圖的魚形和直方圖是示意。", "確定",
           ("E1-02", "E1-04", "E1-08", "T81"))


def build(bk):
    bk.chapter("simtruth", "模擬器給的答案，考了哪幾題",
               "上一章看模擬器怎麼造出一顆有答案的腫瘤。這一章看它寫下了哪些答案，建樹論文又拿哪幾項來打分數。")
    answers_vs_scored(bk); metric_kinds(bk); method_matrix(bk); phase_truth(bk); read_truth(bk)
    bk.chapter("simreal", "模擬器像真實腫瘤嗎",
               "答案是模擬器自己放的。放的方式符不符合腫瘤演化？研究者又怎麼證明模擬「接近真實」？這一章看 SNV 的座標、落在哪一份、樹的參數，以及已發表模擬器的驗證做法。")
    coordinates(bk); which_copy(bk); hypotheses_grid(bk); params_vs_tumor(bk)
    proof_ways(bk); smchet_side_by_side(bk); same_data(bk)
