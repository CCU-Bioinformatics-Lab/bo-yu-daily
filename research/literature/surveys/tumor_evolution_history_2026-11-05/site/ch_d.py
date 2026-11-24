"""How bulk tree-building software goes from reads to a clone tree, step by step.

Added 2026-11-07. Source: research/methods_tree_reconstruction_pipeline_2026-11-07.md (tool behaviour read from
papers and code there). Same visual language as the other chapters. No simulator decisions here.
"""
from lib import S
from ch_c import edge, pile, tick, tree_node


def pipeline_overview(bk):
    rows = [("找突變", "突變清單和每個位置的 read 數", "找到的都是真的 somatic 突變"),
            ("算 VAF", "帶突變的 read ÷ 全部 read", "read 是隨機抽到的（binomial）"),
            ("估 purity 和 CN", "腫瘤細胞比例、每段 DNA 有幾份", "大部分 CN 改變是所有腫瘤細胞都有"),
            ("換成 CCF", "多少腫瘤細胞帶這個突變", "知道突變落在幾份上（multiplicity）"),
            ("分群", "CCF 相近的突變 = 一個 clone", "同一群共用一個 CCF；ISA"),
            ("排樹", "所有和規則相容的樹", "perfect phylogeny，所以有 sum rule"),
            ("選樹", "一棵代表樹，加上其他候選", "分數最高的最接近真相")]
    h0, rh = 64, 64
    s = S("pipe-1", 800, h0 + rh * len(rows) + 10)
    s.text(150, 30, "軟體做的事", "h", "middle")
    s.text(330, 30, "長什麼樣子", "h", "middle")
    s.text(590, 30, "這一步靠的假設", "h", "middle")
    for i, (name, out, assume) in enumerate(rows):
        cy = h0 + i * rh + rh / 2 - 10
        s.rect(20, cy - 26, 760, 52, "panel" if i % 2 == 0 else "paper", r=8)
        s.circle(44, cy, 14, "ink")
        s.text(44, cy + 5, str(i + 1), "b", "middle", "paper")
        s.text(68, cy - 4, name, "b")
        s.text(68, cy + 16, out, "s")
        if i == 0:
            pile(s, 302, cy - 17, 6, 2, w=56, h=4, gap=2)
        elif i == 1:
            s.rect(282, cy - 8, 96, 16, "panel2", r=3); s.rect(282, cy - 8, 32, 16, "mut", r=3)
        elif i == 2:
            for k in range(8):
                s.circle(290 + (k % 4) * 22, cy - 9 + (k // 4) * 18, 7.5, "c1" if k % 3 else "normal", "cellline", 1)
        elif i == 3:
            s.rect(282, cy - 8, 96, 16, "panel2", r=3); s.rect(282, cy - 8, 58, 16, "c2", r=3)
        elif i == 4:
            for k, (x, c) in enumerate([(292, "c3"), (300, "c3"), (296, "c3"), (330, "c2"), (338, "c2"), (366, "c1"), (372, "c1"), (360, "c1")]):
                s.circle(x, cy - 8 + (k % 3) * 8, 4, c, "cellline", .6)
        elif i == 5:
            a, b, c = (330, cy - 16), (310, cy + 14), (350, cy + 14)
            edge(s, a, b, sw=2); edge(s, a, c, sw=2)
            for p, col in [(a, "c1"), (b, "c2"), (c, "c3")]:
                s.circle(*p, 7, col, "cellline", 1)
        else:
            for k, f in enumerate([.9, .7, .45, .3]):
                s.rect(290 + k * 22, cy + 16 - 32 * f, 16, 32 * f, "c1" if k == 0 else "panel3", r=2)
        s.text(410, cy + 5, assume, "t")
        if i < len(rows) - 1:
            s.arrow(44, cy + 16, 44, cy + rh - 16, sw=2, head=6)
    bk.fig(s, "從 read 到樹：七個步驟", "不管哪一套軟體，大致都走這七步。每一步都靠一個假設。前一步錯了，錯誤會一路傳到最後的樹。",
           "軟體的差別不在走哪幾步，而在哪幾步用機率一起推，哪幾步先固定答案再往下走。",
           "這是方法綜述整理的通用流程。本頁列的建樹軟體都不自己估 purity 和 CN，全部當外部輸入。", "確定", ("E9-02",))


def first_step_errors(bk):
    s = S("pipe-2", 800, 345)
    s.text(40, 32, "錯誤 1：germline SNP 被當成腫瘤突變（purity 60%）", "b")
    pile(s, 50, 50, 20, 10, w=48, h=3.5, gap=1.8)
    s.text(74, 170, "10/20", "n", "middle")
    s.arrow(120, 100, 180, 100, "換算", sw=2.5)
    x0, W = 200, 200
    s.rect(x0, 88, W, 24, "panel2", r=4)
    s.rect(x0, 88, W, 24, "c1", r=4)
    s.rect(x0 + W, 88, W * .67, 24, "mut", r=4, op=.85)
    s.line(x0 + W, 74, x0 + W, 126, "ink", 2, dash=True)
    s.text(x0 + W, 68, "100%", "n", "middle")
    s.text(x0 + 10, 144, "CCF 算出 167%：不可能", "s")
    s.lines(560, 92, ["正常細胞也有這個 SNP，", "所以比例被灌高，", "變成一群假的 clone。"], "s", "start", 18)
    s.line(30, 186, 770, 186, "line", 1.5)
    s.text(40, 214, "錯誤 2：小 clone 的突變被漏掉（purity 60%，depth 30）", "b")
    pile(s, 50, 228, 30, 1, w=48, h=2, gap=.8)
    s.text(74, 330, "1/30", "n", "middle")
    s.arrow(120, 262, 180, 262, "雜訊？", sw=2.5)
    s.xmark(210, 262, 10, "mut", 3)
    s.lines(240, 252, ["只有 1 條 read 帶突變，常被當成定序錯誤丟掉。", "這個 clone（CCF 10%）就從資料裡消失。"], "s", "start", 20)
    bk.fig(s, "第一步出錯，後面都跟著錯", "建樹軟體相信第一步給的突變清單。混進假的突變，會多出假的 clone；漏掉真的突變，會少掉真的 clone。",
           "低頻突變不是被軟體「算錯」，而是根本沒進到軟體裡。所以 subclone 的比例常被高估。",
           "SMC-Het 比較 31 個方法：幾乎所有方法都高估 subclonal 突變的比例，比例越低、每份染色體的 read 越少，越嚴重。這是 short read 模擬資料。", "確定", ("E9-02", "T-12"))


def same_vaf(bk):
    s = S("pipe-3", 800, 400)
    s.text(400, 28, "定序看到：20 條 read 有 5 條帶突變，VAF 25%", "h", "middle")
    pile(s, 376, 44, 20, 5, w=48, h=2.4, gap=1)
    panels = [(140, "腫瘤只占一半", "purity 50%、2 份、1 份帶", "CCF 100%",
               ["normal"] * 3 + ["c1"] * 3, [False] * 3 + [True] * 3, 2),
              (400, "只有一半腫瘤細胞帶", "purity 100%、2 份、1 份帶", "CCF 50%",
               ["c1"] * 6, [True] * 3 + [False] * 3, 2),
              (660, "那段 DNA 有 4 份", "purity 100%、4 份、1 份帶", "CCF 100%",
               ["c1"] * 6, [True] * 6, 4)]
    for cx, head, how, ccf, fills, starred, cn in panels:
        s.rect(cx - 120, 120, 240, 250, "panel", r=10)
        s.text(cx, 146, head, "b", "middle")
        for k, (f, st) in enumerate(zip(fills, starred)):
            s.cell(cx - 75 + (k % 3) * 75, 180 + (k // 3) * 42, 16, f, ["mut"] if st else ())
        y0 = 266
        for j in range(cn):
            s.bar(cx - 60, y0 + j * 14, 120, "dad" if j % 2 == 0 else "mom", h=9)
        s.star(cx + 30, y0, 6)
        s.text(cx, 328, how, "s", "middle")
        s.text(cx, 352, ccf, "b", "middle")
    bk.fig(s, "同一個 VAF，三種不同的腫瘤", "VAF 25% 可以是腫瘤只占一半、只有一半腫瘤細胞帶突變，或那段 DNA 有 4 份。要先知道 purity、份數和突變落在幾份上，才能從 VAF 算出 CCF。",
           "只知道總份數還不夠。兩份完全相同的 DNA（cnLOH）總數是 2，但突變可能在 1 份或 2 份上。",
           "軟體處理份數的方式不同：PhyClone 和 PyClone-VI 把幾種可能平均起來；PhyloWGS 看突變和 CN 改變在樹上的先後；Pairtree 要使用者先給；CITUP、ClonEvol 直接假設是 2 份。", "確定", ("E9-02", "T-01", "T-03", "T-05"))


def cluster_first(bk):
    s = S("pipe-4", 800, 345)
    s.text(200, 30, "先分群，再排樹", "h", "middle")
    s.text(600, 30, "分群和排樹一起推", "h", "middle")
    s.line(400, 16, 400, 314, "line", 1.5)
    s.rect(60, 54, 110, 44, "panel", r=8); s.text(115, 81, "分群", "b", "middle")
    s.rect(230, 54, 110, 44, "panel", r=8); s.text(285, 81, "排樹", "b", "middle")
    s.arrow(172, 76, 226, 76, sw=2.5)
    s.text(200, 128, "B、C 兩群太接近，被合成一群", "s", "middle")
    for k in range(5):
        s.circle(150 + k * 9, 160 + (k % 2) * 8, 5, "c2", "cellline", .7)
        s.circle(200 + k * 9, 160 + (k % 2) * 8, 5, "c3", "cellline", .7)
    s.rect(138, 146, 128, 36, None, "ink2", r=12, dash=True)
    a, m = (200, 214), (200, 266)
    edge(s, a, m)
    tree_node(s, *a, "A", "c1", 14)
    s.circle(*m, 18, "c2", "cellline", 1.5); s.text(m[0], m[1] + 5, "B+C", "b", "middle", "on")
    s.text(200, 302, "排樹只能拿到一群，修不回來", "s", "middle")
    s.text(200, 326, "CONIPHER、Pairtree、LICHeE、CITUP、ClonEvol", "s", "middle")
    s.rect(470, 54, 110, 44, "panel", r=8); s.text(525, 81, "分群", "b", "middle")
    s.rect(640, 54, 110, 44, "panel", r=8); s.text(695, 81, "排樹", "b", "middle")
    s.path("M582 66 C 605 52, 615 52, 638 66", "ink2", 2.5); s.poly([(638, 66), (628, 60), (630, 70)], "ink2")
    s.path("M638 88 C 615 102, 605 102, 582 88", "ink2", 2.5); s.poly([(582, 88), (592, 94), (590, 84)], "ink2")
    s.text(610, 128, "樹不合，就回頭重新分群", "s", "middle")
    a, b, c = (610, 170), (570, 236), (650, 236)
    edge(s, a, b); edge(s, a, c)
    tree_node(s, *a, "A", "c1", 14); tree_node(s, *b, "B", "c2", 14); tree_node(s, *c, "C", "c3", 14)
    s.text(610, 302, "B、C 分得開，樹也對", "s", "middle")
    s.text(610, 326, "PhyClone、PhyloWGS", "s", "middle")
    bk.fig(s, "先分群，還是一起推", "多數軟體先把突變分群，再拿群來排樹。分群錯了，排樹沒辦法修正。少數軟體把分群和排樹放在同一個模型裡，可以互相修正。",
           "一起推也不是萬能：PhyClone 如果先收到別人分好的群，就不能再把一群拆開。",
           "先分群：CONIPHER（內部用 PyClone）、Pairtree、LICHeE、CITUP、ClonEvol。一起推：PhyloWGS、PhyClone。", "確定", ("T-01", "T-03", "T-04", "T-05"))


def rule_enforcement(bk):
    s = S("pipe-5", 800, 300)
    s.text(400, 26, "父母 100%，兩個孩子估出來是 60% 和 44%：加起來 104%", "h", "middle")
    panels = [(140, "硬規定", "模型裡永遠不會超過", "PhyClone、PhyloWGS、Pairtree"),
              (400, "統計檢定", "差得不明顯，就不算違反", "CONIPHER、ClonEvol、SCHISM"),
              (660, "加容忍度", "超過一點點也放行", "LICHeE、CONIPHER（+10）")]
    for i, (cx, head, how, tools) in enumerate(panels):
        x0, W = cx - 110, 200
        s.rect(cx - 125, 46, 250, 240, "panel", r=10)
        s.text(cx, 72, head, "b", "middle")
        s.rect(x0, 92, W, 22, "c1", r=3); s.text(x0 + W / 2, 108, "父母 100%", "s", "middle", "on")
        b, c = (.6, .44) if i else (.577, .423)
        s.rect(x0, 128, W * b, 22, "c2", r=3)
        s.rect(x0 + W * b, 128, W * c, 22, "c3", r=3)
        s.line(x0 + W, 84, x0 + W, 160, "mut", 1.5, dash=True)
        if i == 0:
            s.text(cx, 180, "孩子被壓回 100% 以內", "s", "middle")
        elif i == 1:
            lo, hi = x0 + W * .94, x0 + W * 1.12
            s.line(lo, 139, hi, 139, "ink", 2.5); s.line(lo, 132, lo, 146, "ink", 2.5); s.line(hi, 132, hi, 146, "ink", 2.5)
            s.text(cx, 180, "誤差跨過 100%：放行", "s", "middle")
        else:
            s.rect(x0 + W, 124, W * .1, 30, "hl", r=2, op=.9)
            s.text(cx, 180, "100–110% 是放行區", "s", "middle")
        s.text(cx, 222, how, "t", "middle")
        s.text(cx, 260, tools, "s", "middle")
    bk.fig(s, "同一條 sum rule，三種執行方式", "比例是估計值，孩子加起來常會稍微超過父母。軟體有三種處理法：在模型裡規定不能超過、用統計檢定判斷是否真的超過，或是給一個容忍範圍。",
           "放行得越寬，留下的樹越多；管得越嚴，越可能因為雜訊刪掉真的樹。",
           "CONIPHER 每塊樣本做 Wilcoxon 檢定，並允許每層總和比 trunk 上界多 10。LICHeE 在每塊樣本加誤差邊界。ClonEvol 用 bootstrap。突變消失（Dollo）只有 PhyClone 用 outlier 吸收，其他工具在讀到的程式裡沒有 loss 模型。", "確定", ("T-01", "T-04", "T-07", "T-08"))


def choose_tree(bk):
    s = S("pipe-6", 800, 320)
    s.text(400, 28, "兩棵樹都和資料相容，各有一個分數", "h", "middle")
    trees = [(260, .52, "branch", ["B", "C"]), (540, .48, "chain", ["B", "C"])]
    col = {"A": "c1", "B": "c2", "C": "c3"}
    for cx, score, kind, (x, y) in trees:
        if kind == "branch":
            a, b, c = (cx, 60), (cx - 34, 120), (cx + 34, 120)
            edge(s, a, b); edge(s, a, c)
        else:
            a, b, c = (cx, 52), (cx, 94), (cx, 136)
            edge(s, a, b); edge(s, b, c)
        for p, lab in zip((a, b, c), ["A", x, y]):
            tree_node(s, *p, lab, col[lab], 13)
        h = 70 * score / .52
        s.rect(cx - 30, 240 - h, 60, h, "c1" if score == .52 else "panel3", r=3)
        s.text(cx, 260, f"{int(score * 100)}%", "n", "middle")
    s.line(40, 240, 760, 240, "line2", 1.5)
    s.text(260, 158, "分數最高", "s", "middle")
    s.text(400, 290, "第一名只比第二名高一點：只報一棵，等於丟掉其他說得通的歷史", "t", "middle")
    bk.fig(s, "選樹：分數最高的不一定是答案", "軟體最後要交出一棵樹。分數接近時，挑哪一棵常常是任意的，所以好的做法是同時報告其他候選和不確定性。",
           "分數是「在模型的假設下」最好，不是「真實歷史」的機率。假設錯了，分數再高也沒用。",
           "PhyClone 輸出 MAP 樹和 consensus 樹；CONIPHER 輸出預設樹加所有替代樹；Pairtree 輸出樹的 posterior。方法綜述建議報告不確定性。", "確定", ("E9-02", "T-01", "T-03", "T-04"))


TOOLS = [("PhyClone", "read 數", "模型內", "一起推", "硬規定", "有", "可用，證據最薄"),
         ("PyClone-VI", "read 數", "模型內", "只分群", "—", "沒有", "可用，不給樹"),
         ("Pairtree", "read 數", "使用者給", "先分群", "硬規定", "有", "可用"),
         ("CONIPHER", "read 數", "使用者給", "先分群", "檢定＋容忍", "有", "為多塊樣本設計"),
         ("PhyloWGS", "read 數", "模型內", "一起推", "硬規定", "有", "可用，很慢"),
         ("CITUP", "VAF", "當成 2 份", "先分群", "約束", "有", "沒查到"),
         ("LICHeE", "VAF", "不校正", "先分群", "容忍", "有", "失去分組依據"),
         ("ClonEvol", "VAF／CCF", "當成 2 份", "用別人的", "bootstrap", "全部列出", "可用"),
         ("SCHISM", "CCF", "使用者給", "有分群", "檢定", "有", "建議 ≥ 3 塊"),
         ("CALDER", "read 數", "當成 2 份", "用別人的", "硬＋時間", "有", "要多個時間點"),
         ("MEDICC2", "只用 CN", "—", "不分群", "最少事件", "樣本樹", "至少 2 塊")]


def tool_table(bk):
    rh = 30
    s = S("pipe-7", 800, 70 + rh * len(TOOLS))
    cols = [(24, "軟體"), (134, "吃什麼"), (224, "CN 怎麼處理"), (334, "分群"), (424, "sum rule"), (534, "給樹？"), (614, "只有一塊 bulk")]
    for x, h in cols:
        s.text(x, 34, h, "b")
    s.line(20, 46, 780, 46, "line2", 1.5)
    good = {"read 數", "模型內", "一起推", "硬規定", "有", "可用", "可用，證據最薄", "全部列出"}
    bad = {"當成 2 份", "不校正", "失去分組依據", "至少 2 塊", "建議 ≥ 3 塊", "要多個時間點", "沒有", "可用，不給樹", "為多塊樣本設計"}
    for i, row in enumerate(TOOLS):
        y = 70 + i * rh
        if i % 2 == 0:
            s.rect(20, y - 20, 760, rh, "panel", r=4)
        for (x, _), val in zip(cols, row):
            if x == 24:
                s.text(x, y, val, "b")
                continue
            dot = "stok" if val in good else ("stdis" if val in bad else None)
            if dot:
                s.circle(x + 5, y - 5, 5, dot)
                s.text(x + 15, y, val, "s")
            else:
                s.text(x + 15, y, val, "s")
    bk.fig(s, "常見建樹軟體一覽", "每一列是一套軟體，每一欄是流程裡的一個選擇。綠點是對單一 long read bulk 樣本比較有利的做法，橘點是限制。",
           "「可用」只表示軟體能跑一塊樣本，不表示一塊樣本就能得到可靠的樹。",
           "表中行為來自論文摘要和程式；Pairtree、LICHeE、ClonEvol、CALDER、SCHISM、CITUP 沒讀全文。列出的軟體都沒有讀「同一條 read 上的兩個突變」這種 long read 資訊。LICHeE 那格是推論。", "確定",
           ("T-01", "T-02", "T-03", "T-04", "T-05", "T-06", "T-07", "T-08", "T-09", "T-10", "T-11"))


def one_sample(bk):
    s = S("pipe-8", 800, 380)
    s.text(200, 30, "一塊 bulk 能知道", "h", "middle")
    s.text(600, 30, "一塊 bulk 很難知道", "h", "middle")
    s.line(400, 16, 400, 276, "line", 1.5)
    can = ["有沒有 subclone", "比例加起來超過 100%：一定是直線", "clonal 那一群，和它的直接後代", "少數分枝：和 CN 改變矛盾，", "或同一條 long read 上互斥"]
    cant = ["分枝還是直線（一般情況）", "crossing rule：完全用不上", "比例很接近的兩個 clone", "樹的深層結構", "只靠 CN 的樹（MEDICC2 要 2 塊）"]
    for k, t in enumerate(can):
        y = 66 + k * 40 - (14 if k == 4 else 0)
        if k != 4:
            tick(s, 44, y - 5)
        s.text(64, y, t, "t")
    for k, t in enumerate(cant):
        y = 66 + k * 40
        s.xmark(444, y - 5, 7, "mut", 3)
        s.text(464, y, t, "t")
    s.rect(40, 290, 720, 74, "panel", r=8)
    s.text(400, 318, "能看到多少，看每份染色體分到幾條 read（NRPCC）", "t", "middle")
    s.text(400, 344, "SMC-Het 建議：只有一塊樣本時，NRPCC 至少 32", "s", "middle")
    bk.fig(s, "只有一塊 bulk 樣本時", "一塊樣本看得出有沒有 subclone，也能靠 sum rule 確定部分直線關係。但分枝和直線一般分不出來，深層的樹形也不可靠。",
           "方法綜述的作者建議，建樹一般應限於多樣本研究。這正是只用一塊 bulk 時要補資訊的原因。",
           "SMC-Het 的 31 個方法中，只有 clonal 那一群和它的直接後代比較可靠；方法的選擇解釋了 19–35% 的分數差異。NRPCC = purity × depth ÷ (purity × 平均份數 + 2 ×（1 − purity）)。這是 short read 模擬資料。", "確定", ("E9-02", "T-12"))


def build(bk):
    bk.chapter("pipeline", "建樹軟體的流程", "")
    pipeline_overview(bk); first_step_errors(bk); same_vaf(bk); cluster_first(bk)
    rule_enforcement(bk); choose_tree(bk); tool_table(bk); one_sample(bk)
