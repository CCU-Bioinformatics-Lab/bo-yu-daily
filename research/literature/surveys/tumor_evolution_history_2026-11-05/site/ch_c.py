"""Chapters on the rules that tree-building tools assume and on how fast mutations accumulate.

Added 2026-11-07. Same visual language as ch_a and ch_b: cells are circles, a mutation is a red star,
clones are green, purple and gold. No simulator decisions here.
"""
from lib import S


def tree_node(s, x, y, label, fill="c1", r=17):
    s.circle(x, y, r, fill, "cellline", 1.5)
    s.text(x, y + 5, label, "b", "middle", "on")


# ---- Two-view drawings: bulk on the left, tree on the right ----

def two_views(name, h):
    s = S(name, 800, h)
    s.rect(10, 8, 380, h - 16, "paper", "line", r=10)
    s.rect(410, 8, 380, h - 16, "paper", "line", r=10)
    s.text(200, 34, "Bulk 定序視角", "h", "middle")
    s.text(600, 34, "腫瘤演化樹視角", "h", "middle")
    return s


def pile(s, x, y, n, alt, w=50, h=4, gap=2.5):
    """A pile of n short reads over one position; alt of them carry the mutation (red star)."""
    site = x + w / 2
    s.line(site, y - 6, site, y + n * (h + gap) + 2, "line2", 1, dash=True)
    marked = {round(k * n / alt) for k in range(alt)} if alt else set()
    for i in range(n):
        yy = y + i * (h + gap)
        s.rect(x + (((i * 17) % 21) - 10) * .5, yy, w, h, "panel3", r=2)
        if i in marked:
            s.star(site, yy + h / 2, 3.8)


def tick(s, x, y):
    s.path(f"M{x - 8} {y} L{x - 2} {y + 6} L{x + 9} {y - 7}", "stok", 3.5)


def edge(s, a, b, c="line2", sw=2.5, dash=False):
    s.line(a[0], a[1], b[0], b[1], c, sw, dash)


def view1():
    s = two_views("rules-1v", 320)
    def col(dx, dy):
        return "c3" if dx > .35 else ("c2" if dx > -.2 else "c1")
    s.cluster(80, 125, 52, 48, col, r=5.5)
    s.text(80, 196, "混在一起的細胞", "s", "middle")
    s.arrow(138, 125, 168, 125, sw=2.5)
    s.text(152, 108, "定序", "s", "middle")
    for x, name, alt, ccf in [(180, "A", 10, 100), (250, "B", 6, 60), (320, "C", 3, 30)]:
        pile(s, x, 62, 20, alt, w=48)
        s.text(x + 24, 210, f"{name}  {alt}/20", "b", "middle")
        s.text(x + 24, 230, f"CCF {ccf}%", "n", "middle")
    s.text(200, 266, "VAF × 2 = CCF（純腫瘤、兩份拷貝時）", "s", "middle")
    s.text(200, 288, "read 不記得自己來自哪個細胞", "s", "middle")
    # Right: two trees, both fit.
    a, b, c = (500, 75), (500, 140), (500, 205)
    edge(s, a, b); edge(s, b, c)
    for p, lab, col_, pct in [(a, "A", "c1", "100%"), (b, "B", "c2", "60%"), (c, "C", "c3", "30%")]:
        tree_node(s, *p, lab, col_, 16)
        s.text(p[0] + 24, p[1] + 5, pct, "n")
    a, b, c = (680, 75), (640, 150), (720, 150)
    edge(s, a, b); edge(s, a, c)
    tree_node(s, *a, "A", "c1", 16); s.text(a[0] + 24, a[1] + 5, "100%", "n")
    tree_node(s, *b, "B", "c2", 16); s.text(b[0] - 24, b[1] + 5, "60%", "n", "end")
    tree_node(s, *c, "C", "c3", 16); s.text(c[0] + 24, c[1] + 5, "30%", "n")
    tick(s, 470, 245); s.text(484, 250, "說得通", "s")
    tick(s, 650, 245); s.text(664, 250, "說得通", "s")
    s.text(600, 288, "同一組比例，兩棵樹都說得通", "t", "middle")
    return s


def view2():
    s = two_views("rules-2v", 340)
    s.text(200, 58, "同一段染色體上的 read", "s", "middle")
    dip = (175, 285)
    for r in range(8):
        y = 70 + r * 13
        color = "dad" if r < 4 else "mom"
        x = 30 - ((r * 23) % 50)
        while x < 370:
            a, b = max(x, 30), min(x + 56, 370)
            mid = (a + b) / 2
            lost = r in (1, 2, 3) and dip[0] - 10 < mid < dip[1] + 10
            if b - a > 8 and not lost:
                s.rect(a, y, b - a, 7, color, r=3)
            x += 62
    s.line(230, 64, 230, 172, "line2", 1, dash=True)
    s.star(230, 73.5, 6)
    s.path(f"M30 235 L30 187 L{dip[0]} 187 L{dip[0]} 205 L{dip[1]} 205 L{dip[1]} 187 L370 187 L370 235 Z", None, 0, "panel3")
    s.text(230, 225, "depth 變淺", "s", "middle")
    s.text(100, 225, "depth", "s", "middle")
    s.text(200, 270, "藍 = 爸爸那條（HP1），橘 = 媽媽那條（HP2）", "s", "middle")
    s.text(200, 292, "掉了爸爸那段的細胞：沒有藍色 read，也沒有星", "s", "middle")
    s.text(200, 314, "→ 星的 CCF 看起來變低，像較晚的小 clone", "s", "middle")
    # Right: the star stays on its edge; one branch loses it.
    root, A, B, C = (600, 62), (600, 140), (525, 225), (675, 225)
    s.circle(*root, 10, "normal", "cellline")
    edge(s, root, A, "c1", 5); s.star(600, 100, 9); s.text(614, 105, "a 出現", "s")
    edge(s, A, B, "c2", 4); edge(s, A, C, "c3", 4)
    tree_node(s, *A, "A", "c1", 16); tree_node(s, *B, "B", "c2", 16); tree_node(s, *C, "C", "c3", 16)
    s.star(645, 185, 9, "panel3"); s.xmark(645, 185, 10, "mut", 2.5)
    s.text(662, 182, "a 掉了", "s")
    s.text(525, 262, "帶 a", "s", "middle")
    s.text(675, 262, "沒有 a", "s", "middle")
    s.text(600, 296, "a 只出現一次；C 那支把它弄丟", "t", "middle")
    s.text(600, 318, "不允許消失的軟體，會把 a 放錯位置", "s", "middle")
    return s


def view3():
    s = two_views("rules-3v", 330)
    s.text(200, 58, "只看到每顆星的比例", "s", "middle")
    for i, (lab, f, txt) in enumerate([("a", 1, "100%"), ("b", .5, "50%"), ("c", .33, "33%"), ("d", .33, "33%")]):
        y = 72 + i * 26
        s.text(46, y + 13, lab, "b", "middle")
        s.rect(60, y, 230, 16, "panel2", r=3)
        s.rect(60, y, 230 * f, 16, "mut", r=3)
        s.text(300, y + 13, txt, "n")
    s.text(200, 200, "一條 long read 蓋到 b 和 d", "s", "middle")
    s.rect(60, 214, 270, 10, "ink2", r=5)
    s.star(120, 219, 8); s.star(270, 219, 8)
    s.text(120, 246, "b", "b", "middle"); s.text(270, 246, "d", "b", "middle")
    s.text(200, 272, "→ b、d 在同一個細胞的同一條 DNA 上", "s", "middle")
    s.text(200, 296, "其他情況，只能從比例猜誰包住誰", "s", "middle")
    # Right: highlight one root-to-clone path.
    root, n1, n2, n3, n4 = (600, 55), (600, 120), (520, 195), (680, 195), (520, 270)
    for a, b in [(root, n1), (n1, n2), (n2, n4)]:
        edge(s, a, b, "hl", 16)
    s.circle(*root, 10, "normal", "cellline")
    edge(s, root, n1, "c1", 5); s.star(616, 88, 8); s.text(630, 93, "a", "b")
    edge(s, n1, n2, "c2", 4); s.star(553, 157, 8); s.text(536, 152, "b", "b", "end")
    edge(s, n1, n3, "c3", 4); s.star(647, 157, 8); s.text(664, 152, "c", "b")
    edge(s, n2, n4, "c4", 4); s.star(536, 233, 8); s.text(550, 238, "d", "b")
    for p, c in [(n1, "c1"), (n2, "c2"), (n3, "c3"), (n4, "c4")]:
        tree_node(s, *p, "", c, 13)
    s.text(542, 275, "這個 clone 帶 a、b、d", "s")
    s.text(600, 312, "b、c 在不同分枝 = 不重疊", "t", "middle")
    return s


def view4():
    s = two_views("rules-4v", 310)
    x0, W = 60, 240
    s.line(x0 + W, 52, x0 + W, 200, "mut", 1.5, dash=True)
    s.text(x0 + W, 50, "父母 100%", "n", "middle")
    for y, head, err, verdict in [(92, "depth 低", 15, "誤差跨過 100%：不一定超過"),
                                  (182, "depth 高", 1.5, "確定超過 → B、C 不是兄弟")]:
        s.text(x0, y - 24, head, "b")
        s.rect(x0, y - 11, W * .6, 22, "c2", r=3)
        s.rect(x0 + W * .6, y - 11, W * .45, 22, "c3", r=3)
        s.text(x0 + W * .3, y + 5, "B", "b", "middle", "on")
        s.text(x0 + W * .825, y + 5, "C", "b", "middle", "on")
        lo, hi = x0 + W * (1.05 - err / 100), x0 + W * (1.05 + err / 100)
        s.line(lo, y, hi, y, "ink", 2.5)
        s.line(lo, y - 7, lo, y + 7, "ink", 2.5); s.line(hi, y - 7, hi, y + 7, "ink", 2.5)
        s.text(x0, y + 34, verdict, "s")
    s.rect(60, 240, 18, 12, "c2", r=2); s.text(84, 251, "B 60%", "s")
    s.rect(150, 240, 18, 12, "c3", r=2); s.text(174, 251, "C 45%", "s")
    s.text(200, 282, "比例是從 read 數估的，黑線是誤差", "s", "middle")
    # Right: an icicle. Children sit under their parent; widths are shares of the tumor.
    X, R = 440, 320
    def block(a, b, y, fill, lab, color="on"):
        s.rect(X + a * R, y, (b - a) * R - 2, 36, fill, r=3)
        s.text(X + (a + b) / 2 * R, y + 23, lab, "s" if fill == "panel2" else "b", "middle", None if fill == "panel2" else color)
    block(0, 1, 62, "c1", "A 100%")
    block(0, .6, 106, "c2", "B 60%")
    block(.6, .85, 106, "c4", "D 25%")
    block(.85, 1, 106, "panel2", "停在 A")
    block(0, .45, 150, "c3", "C 45%")
    block(.45, .6, 150, "panel2", "停在 B")
    s.text(600, 228, "孩子的寬度加起來 ≤ 父母", "t", "middle")
    s.text(600, 254, "灰色 = 停在父母、沒再分出去的細胞", "s", "middle")
    s.text(600, 282, "上面是祖先，往下是後代", "s", "middle")
    return s


def view5():
    s = two_views("rules-5v", 310)
    s.text(105, 70, "一顆腫瘤，切兩塊", "s", "middle")
    def col(dx, dy):
        if dx < -.05:
            return "c2" if dy < .2 else ("c3" if dy < .75 else "c1")
        return "c3" if dy > -.15 else ("c2" if dy < -.6 else "c1")
    s.cluster(105, 150, 70, 56, col, r=5.5)
    s.rect(50, 118, 52, 52, None, "ink", r=2, sw=2.5)
    s.rect(112, 128, 52, 52, None, "ink", r=2, sw=2.5)
    s.text(76, 230, "切片 1", "s", "middle"); s.text(138, 230, "切片 2", "s", "middle")
    s.arrow(182, 128, 212, 100, sw=2); s.arrow(182, 172, 212, 190, sw=2)
    for y, title, b, c in [(72, "切片 1", .6, .3), (162, "切片 2", .2, .5)]:
        s.text(226, y, title, "b")
        for k, (lab, f, fill) in enumerate([("B", b, "c2"), ("C", c, "c3")]):
            yy = y + 12 + k * 22
            s.text(232, yy + 12, lab, "b", "middle")
            s.rect(244, yy, 120 * f, 14, fill, r=3)
            s.text(250 + 120 * f, yy + 12, f"{int(f * 100)}%", "n")
    s.text(200, 262, "每塊各算一次 CCF", "s", "middle")
    s.text(200, 286, "切片 2 裡 C 比 B 多", "s", "middle")
    # Right: the straight tree survives one sample, dies with two.
    def chain(y):
        pts = [(455, y), (510, y), (565, y)]
        edge(s, pts[0], pts[1]); edge(s, pts[1], pts[2])
        for p, lab, c in zip(pts, "ABC", ["c1", "c2", "c3"]):
            tree_node(s, *p, lab, c, 13)
    def branch(y):
        a, b, c = (655, y), (710, y - 23), (710, y + 23)
        edge(s, a, b); edge(s, a, c)
        for p, lab, cc in [(a, "A", "c1"), (b, "B", "c2"), (c, "C", "c3")]:
            tree_node(s, *p, lab, cc, 13)
    s.text(430, 66, "只看切片 1", "b")
    chain(105); tick(s, 598, 105); branch(105); tick(s, 750, 105)
    s.text(430, 176, "加上切片 2", "b")
    chain(215); s.xmark(510, 215, 28, "mut", 4); branch(215); tick(s, 750, 215)
    s.text(510, 268, "直線：C 是 B 的後代", "s", "middle")
    s.text(690, 268, "分枝：B、C 是兄弟", "s", "middle")
    s.text(600, 292, "樣本越多，剩下的樹越少", "s", "middle")
    return s


def view6():
    import random
    s = two_views("rules-6v", 310)
    x0, W = 50, 300
    def strip(y, sd, seed):
        rnd = random.Random(seed)
        s.line(x0, y, x0 + W, y, "line2", 2)
        stack = {}
        for v, c in [(.3, "c3"), (.5, "c2"), (.9, "c1")]:
            for _ in range(8):
                u = min(max(v + rnd.gauss(0, sd), 0), 1)
                k = round(u / .025)
                n = stack.get(k, 0); stack[k] = n + 1
                s.circle(x0 + k * .025 * W, y - 7 - n * 8, 3.6, c, "cellline", .6)
    s.text(200, 58, "depth 高：一團一團分得開", "s", "middle")
    strip(110, .018, 3)
    s.text(200, 150, "depth 低：團變寬、黏在一起", "s", "middle")
    strip(222, .07, 5)
    s.rect(x0 + .13 * W, 168, .52 * W, 62, None, "ink2", r=10, dash=True)
    s.text(x0, 244, "0", "n", "middle"); s.text(x0 + W, 244, "100%", "n", "middle")
    s.text(200, 280, "每個點 = 一個突變；顏色 = 真正的 clone", "s", "middle")
    # Right: true tree, one extra cluster, one missing cluster.
    for cx, head in [(480, "真的樹"), (600, "多分一群"), (720, "少分一群")]:
        s.text(cx, 64, head, "b", "middle")
    a, b, c = (480, 100), (480, 160), (480, 220)
    edge(s, a, b); edge(s, b, c)
    tree_node(s, *a, "A", "c1", 15); tree_node(s, *b, "B", "c2", 15); tree_node(s, *c, "C", "c3", 15)
    a, b, c, f = (590, 100), (590, 160), (590, 220), (645, 160)
    edge(s, a, b); edge(s, b, c); edge(s, a, f, dash=True)
    tree_node(s, *a, "A", "c1", 15); tree_node(s, *b, "B", "c2", 15); tree_node(s, *c, "C", "c3", 15)
    s.circle(*f, 15, "panel2", "ink2", 1.5, dash=True); s.text(f[0], f[1] + 5, "?", "b", "middle")
    a, m = (720, 100), (720, 165)
    edge(s, a, m)
    tree_node(s, *a, "A", "c1", 15)
    s.circle(*m, 20, "c2", "cellline", 1.5); s.text(m[0], m[1] + 5, "B+C", "b", "middle", "on")
    s.text(480, 258, "3 個節點", "s", "middle")
    s.text(600, 258, "多一個假的", "s", "middle")
    s.text(720, 258, "少一個", "s", "middle")
    s.text(600, 288, "分幾群，樹就有幾個節點", "t", "middle")
    return s


def rules(bk):
    bk.chapter("rules", "建樹的規則",
               "Bulk 資料只有比例，同一份資料可以對應很多棵樹。建樹軟體靠幾條生物規則刪掉不可能的樹。這一章一條一條看：規則說什麼、什麼時候會破。")

    # 8.1 Why rules: three candidate trees, one ruled out, two remain.
    s = S("rules-1", 800, 330)
    s.text(150, 28, "資料：三個突變各在多少腫瘤細胞", "h", "middle")
    for i, (name, f, col) in enumerate([("A", 1.0, "c1"), ("B", .6, "c2"), ("C", .3, "c3")]):
        y = 68 + i * 46
        s.text(40, y + 6, name, "b", "middle")
        s.rect(60, y - 11, 200, 22, "panel2", r=3)
        s.rect(60, y - 11, 200 * f, 22, col, r=3)
        s.text(268, y + 6, f"{int(f * 100)}%", "n")
    s.text(150, 220, "只有比例，沒有「誰在誰裡面」", "s", "middle")
    s.line(318, 20, 318, 300, "line", 1.5)
    s.text(560, 28, "可能的樹（上面是祖先）", "h", "middle")
    trees = [(400, "A 生 B，B 生 C", [("A", 0, "c1"), ("B", 1, "c2"), ("C", 2, "c3")], [(0, 1), (1, 2)], None),
             (560, "A 同時生 B 和 C", [("A", 0, "c1"), ("B", 1, "c2"), ("C", 1, "c3")], [(0, 1), (0, 2)], None),
             (720, "A 生 C，C 生 B", [("A", 0, "c1"), ("C", 1, "c3"), ("B", 2, "c2")], [(0, 1), (1, 2)], "x")]
    for cx, cap, nodes, edges, mark in trees:
        pos = []
        same = [n[1] for n in nodes]
        for i, (lab, lv, col) in enumerate(nodes):
            k = same[:i].count(lv)
            n_lv = same.count(lv)
            x = cx + (k - (n_lv - 1) / 2) * 50
            pos.append((x, 70 + lv * 62))
        for a, b in edges:
            s.line(pos[a][0], pos[a][1], pos[b][0], pos[b][1], "line2", 2.5)
        for (x, y), (lab, lv, col) in zip(pos, nodes):
            tree_node(s, x, y, lab, col)
        s.text(cx, 236, cap, "s", "middle")
        if mark:
            s.xmark(cx, 132, 34, "mut", 4)
            s.lines(cx, 262, ["C 只有 30%，", "裝不下 60% 的 B"], "s", "middle", 18)
        else:
            s.lines(cx, 262, ["和資料相容"], "s", "middle")
    bk.fig(s, "為什麼需要規則", "規則能刪掉不可能的樹：祖先的細胞一定比後代多。但只有一塊樣本時，常常刪到還剩好幾棵，像這裡左邊兩棵都說得通。",
           "規則刪掉的是「不可能」，不是選出「正確」。剩下的樹要靠更多資料區分，例如多塊樣本、單細胞，或同一條 long read 上的兩個突變。",
           "一篇方法綜述認為，單一樣本找得到 subclone，但對樹形的資訊很弱，建樹一般應限於多樣本研究。", "確定", ("E9-02",),
           views=(view1(), "一塊 bulk 樣本給每個突變一個 VAF：帶突變的 read 佔多少。用 purity 和拷貝數換算後，得到 CCF，也就是左邊的「多少腫瘤細胞帶它」。Bulk 把幾百萬個細胞混在一起，所以不告訴我們哪兩個突變在同一個細胞裡。",
                  "樹的每個節點是一個 clone，每條邊是「父母生出孩子」。規則的工作是從所有排得出的樹裡，刪掉和 CCF 矛盾的樹。只有一塊樣本時，通常會剩好幾棵；這幾棵樹對同一份 bulk 資料都說得通。"))

    # 8.2 Dollo: a mutation appears once but can be lost with the DNA that carries it.
    s = S("rules-2", 800, 300)
    steps = [(120, "① 突變發生", True, False), (400, "② 那一段 DNA 掉了", True, True), (680, "③ 後代看不到突變", False, True)]
    for x, title, has_star, lost in steps:
        s.text(x, 30, title, "h", "middle")
        s.cell(x, 120, 70, "panel")
        if lost:
            s.bar(x - 50, 100, 46, "dad")
            s.bar(x - 4, 100, 54, "dad", dash=True)
        else:
            s.bar(x - 50, 100, 100, "dad")
        s.bar(x - 50, 140, 100, "mom")
        if has_star and not lost:
            s.star(x + 22, 100, 10)
        if has_star and lost:
            s.star(x + 22, 100, 10, "panel3")
    s.arrow(205, 120, 312, 120, sw=3)
    s.arrow(485, 120, 592, 120, sw=3)
    s.rect(40, 214, 720, 70, "panel", r=8)
    s.text(400, 242, "ISA：同一位置只突變一次，而且永遠留著。", "t", "middle")
    s.text(400, 268, "Dollo：同一位置只突變一次，但之後可以跟著那段 DNA 一起消失。", "t", "middle")
    bk.fig(s, "突變也會消失：Dollo 規則", "突變寫在染色體上。那一段染色體掉了，突變就跟著不見。Dollo 規則允許這件事：每個突變只出現一次，但後代可能把它弄丟。",
           "看不到突變，不代表它從來沒發生過。沒考慮消失的軟體，可能把弄丟突變的細胞放錯位置；有些軟體只允許「伴隨拷貝數下降」的消失。",
           "單細胞 12 組資料中，7 組看到突變消失，其中 5 組不在大片段缺失的位置。這不是 long read 資料。", "確定", ("E5-06",),
           views=(view2(), "突變消失後，帶它的細胞變少，bulk 量到的 CCF 會比它真正的祖先低。這個突變看起來就像一個較晚、較小的 subclone。如果消失是因為那段 DNA 掉了，同一區域的 depth 和兩條 HP 的 read 比例也會跟著變，這是 bulk 裡少數看得到的線索。",
                  "在樹上，突變仍然放在它真正出現的那條邊上，再在某個後代分枝標記「這裡弄丟了」。不允許消失的模型做不到這件事，只能把突變移到別的分枝，或多開一個不存在的 clone 來解釋它的 CCF。"))

    # 8.3 Perfect phylogeny: each star once on the tree, kept by all descendants; the table is nested.
    s = S("rules-3", 800, 340)
    s.text(190, 26, "樹：每顆星只出現一次", "h", "middle")
    s.circle(190, 56, 10, "normal", "cellline")
    s.line(190, 66, 190, 112, "c1", 6); s.star(208, 88, 9); s.text(224, 93, "a", "b")
    tree_node(s, 190, 126, "", "c1", 14)
    s.line(190, 140, 110, 196, "c2", 4); s.star(140, 166, 9); s.text(116, 160, "b", "b")
    s.line(190, 140, 270, 196, "c3", 4); s.star(240, 166, 9); s.text(256, 160, "c", "b")
    tree_node(s, 110, 208, "", "c2", 14); tree_node(s, 270, 208, "", "c3", 14)
    s.line(110, 222, 110, 270, "c4", 4); s.star(128, 246, 9); s.text(144, 251, "d", "b")
    tree_node(s, 110, 284, "", "c4", 14)
    s.text(470, 26, "表：每列一個細胞，塗色 = 帶這顆星", "h", "start")
    cols = ["a", "b", "c", "d"]
    cells = [("c1", "a"), ("c2", "ab"), ("c4", "abd"), ("c4", "abd"), ("c3", "ac"), ("c3", "ac")]
    for j, c in enumerate(cols):
        s.text(560 + j * 46, 62, c, "b", "middle")
    for i, (col, has) in enumerate(cells):
        y = 82 + i * 36
        s.cell(500, y + 14, 13, col)
        for j, c in enumerate(cols):
            s.rect(540 + j * 46, y, 40, 28, "mut" if c in has else "panel2", r=3)
    s.text(620, 318, "b 和 c 不重疊；d 整個在 b 裡面", "s", "middle")
    bk.fig(s, "Perfect phylogeny：星星一次出現、一路保留", "把 ISA 和「突變不消失」放在一起，就是 perfect phylogeny。這時每兩個突變的關係只有兩種：一個包住另一個，或完全不重疊。軟體就是靠這個性質把突變排成樹。",
           "只要有一個位置突變兩次，或有一個突變消失，表格就會出現「部分重疊」，排不成一棵乾淨的樹。",
           "細胞株和 PDX 的單細胞資料中，14,068 個 SNV 有 84% 完全符合推論出的樹；breakpoint 是 88%。其餘 16% 的原因沒有拆解。這不是 long read 資料。", "確定", ("E5-04",),
           views=(view3(), "Bulk 看不到右邊這張「細胞 × 突變」的表，只看到每一欄有多少比例塗了色。「包住」或「不重疊」要靠比例的大小間接推，也就是下面兩條規則。例外：兩個突變靠得夠近時，一條 long read 可能同時蓋到兩個，直接看到它們在不在同一條 DNA 上。",
                  "每顆星只放在一條邊上。從根走到某個 clone，路上經過的星，就是這個 clone 帶的全部突變。表格裡的「包住」，在樹上是「在同一條路徑上」；「不重疊」，在樹上是「在不同分枝上」。"))

    # 8.4 Sum rule: children cannot need more cells than the parent has.
    s = S("rules-4", 800, 360)
    s.text(400, 24, "腫瘤有 10 個細胞，全部帶 A。6 個帶 B，5 個帶 C。", "h", "middle")
    def row(y, fills, extra=None):
        for i, f in enumerate(fills):
            s.cell(70 + i * 44, y, 17, f)
        if extra:
            s.cell(70 + len(fills) * 44, y, 17, extra, dash=True, op=.6)
            s.xmark(70 + len(fills) * 44 + 40, y, 12, "mut", 4)
    s.text(40, 72, "如果 B 和 C 是兄弟（不重疊）：", "b")
    row(110, ["c2"] * 6 + ["c3"] * 4, "c3")
    s.text(580, 104, "B 要 6 個，C 要 5 個，", "s"); s.text(580, 124, "共 11 個。只有 10 個，不夠。", "s")
    s.text(40, 182, "所以 C 一定在 B 裡面（C 是 B 的後代）：", "b")
    row(220, ["c3"] * 5 + ["c2"] + ["c1"] * 4)
    s.rect(50, 196, 44 * 6 - 4, 48, None, "c2", r=10, sw=2.5)
    s.text(580, 214, "B 的 6 個裡，有 5 個也帶 C。", "s"); s.text(580, 234, "綠色：只帶 A。", "s")
    s.rect(40, 276, 720, 66, "panel", r=8)
    s.text(400, 302, "Sum rule（鴿籠原理）：兄弟 clone 的比例加起來，不能超過父母。", "t", "middle")
    s.text(400, 328, "很多建樹軟體在計算時直接強制這條。", "s", "middle")
    bk.fig(s, "Sum rule：籠子不夠，鴿子就得疊在一起", "兄弟 clone 的細胞不重疊，所以比例加起來不能超過父母。當兩個突變的比例加起來超過 100%，它們就不可能是兄弟，只能一個在另一個裡面。",
           "這條規則建立在 ISA 和「不消失」上。比例是估計值，有雜訊；比例很接近時，規則也可能誤判。",
           "這主要是建模假設。在查過的關鍵字內，沒找到真實腫瘤違反這條規則的直接量測。本機 haploclone（PhyClone）在計算祖先 CCF 時，會讓祖先至少等於所有子代的總和。", None, (),
           views=(view4(), "在 bulk 裡，這條規則用 CCF 檢查：兩個突變的 CCF 加起來超過父母的 CCF，它們就不能是兄弟。CCF 是從 read 數估出來的；depth 低時誤差大。像 60% 加 45% 這種剛好超過一點的情況，可能只是雜訊造成的誤判。",
                  "在樹上，每個節點的 CCF 至少等於所有子節點 CCF 的總和。多出來的部分，是停在這個節點、沒有再往下長出新 clone 的細胞比例。整棵樹從根往下，比例只能一層一層分出去，不能憑空變多。"))

    # 8.5 Crossing rule: needs two samples.
    s = S("rules-5", 800, 344)
    def piece(x0, title, b, c):
        s.rect(x0, 40, 300, 170, "panel", r=10)
        s.text(x0 + 150, 66, title, "h", "middle")
        for i in range(10):
            col = "c2" if i < b else "normal"
            s.cell(x0 + 46 + i * 25, 104, 10, col)
        s.text(x0 + 18, 109, "B", "b", "middle")
        for i in range(10):
            col = "c3" if i < c else "normal"
            s.cell(x0 + 46 + i * 25, 150, 10, col)
        s.text(x0 + 18, 155, "C", "b", "middle")
        s.text(x0 + 150, 192, f"B {b * 10}%、C {c * 10}%", "n", "middle")
    piece(40, "切片 1", 6, 3)
    piece(460, "切片 2", 2, 5)
    s.rect(40, 230, 720, 100, "paper", "line", r=8)
    s.text(400, 258, "如果 C 是 B 的後代，每一塊切片裡 C 都不能比 B 多。", "t", "middle")
    s.text(400, 284, "切片 2 裡 C 比 B 多，所以 C 不是 B 的後代，兩者是兄弟。", "t", "middle")
    s.text(400, 314, "只有一塊切片時，這條規則用不上。", "s", "middle")
    bk.fig(s, "Crossing rule：要兩塊切片才看得出來", "祖先在每一塊樣本裡都要比後代多。如果兩塊樣本的大小順序反過來，兩者就不可能是祖先和後代，只能是兄弟。",
           "這條規則需要多塊樣本。只有一塊 bulk 樣本時，左右順序看不到反轉，所以分不出直線和分枝。",
           "方法綜述指出：單一樣本找得到 subclone，但它們 \"only weakly informative of the underlying tree\"。", "確定", ("E9-02",),
           views=(view5(), "這條規則要同一個腫瘤的兩塊以上 bulk 樣本，每塊各算一次 CCF。只有一塊時，「B 60%、C 30%」同時符合「C 是 B 的後代」和「B、C 是兄弟」，bulk 資料本身分不出來。",
                  "在樹上，「祖先 → 後代」這條邊要求：每一塊樣本裡，祖先的 CCF 都不小於後代。只要有一塊反過來，這條邊就被刪掉，兩者改成兄弟。樣本越多，能刪掉的邊越多，剩下的樹越少。"))

    # 8.6 Clustering: mutations with the same proportion are treated as one clone.
    s = S("rules-6", 800, 320)
    x0, w, y0 = 70, 660, 150
    s.line(x0, y0, x0 + w, y0, "line2", 2)
    for v, lab in [(0, "0"), (.5, "50%"), (1, "100%")]:
        s.line(x0 + v * w, y0 - 4, x0 + v * w, y0 + 4, "line2", 2)
        s.text(x0 + v * w, y0 + 24, lab, "n", "middle")
    s.text(x0, 40, "每個點是一個突變，位置 = 帶它的腫瘤細胞比例", "h")
    groups = [(1.0, 9, "c1"), (.6, 7, "c2"), (.3, 6, "c3")]
    import random
    random.seed(7)
    for v, n, col in groups:
        for k in range(n):
            s.circle(x0 + (v + random.uniform(-.035, .035)) * w, y0 - 16 - (k % 4) * 15, 6, col, "cellline", .8)
        s.rect(x0 + (v - .055) * w, y0 - 80, .11 * w, 72, None, col, r=8, sw=2, dash=True)
    for k in range(16):
        v = .02 + .1 * (k / 16) ** 1.6
        s.circle(x0 + v * w, y0 - 16 - (k % 5) * 13, 5, "panel3", "cellline", .8)
    s.text(x0 + .07 * w, 72, "尾巴：很多小突變", "s", "middle")
    s.arrow(x0 + .07 * w, 78, x0 + .07 * w, 92, c="ink2", sw=1.5, head=6)
    s.rect(40, 210, 720, 92, "panel", r=8)
    s.text(400, 238, "同一群點 = 同一個 clone，共用一個比例。軟體把每一群當成樹上的一個節點。", "t", "middle")
    s.text(400, 264, "左邊的尾巴是許多很小的 clone，比例各不相同。", "t", "middle")
    s.text(400, 288, "軟體可能把它錯當成一兩個「真的」subclone。", "t", "middle")
    bk.fig(s, "同一群突變，共用一個比例", "建樹軟體先把比例相近的突變分成一群，假設每一群就是一個 clone，然後才排樹。分群錯了，樹也會錯。",
           "比例相近不一定是同一群：不同 clone 可能剛好差不多大。低頻的尾巴也常被誤分成一個假的 subclone。",
           "MOBSTER 的作者指出，分群模型會 \"detect several clusters within the neutral tail that are erroneously identified as subclones\"。這是 short read 資料。", "還在爭論", ("E1-09",),
           views=(view6(), "同一群突變共用一個 CCF，但每個突變的 VAF 都有抽樣雜訊，所以 bulk 上看到的是一團散開的點，不是整齊的一條線。Depth 越低，每團越寬，相鄰兩團越容易黏在一起，看起來像一群。",
                  "樹上一個節點 = 一群突變。分幾群，樹就有幾個節點。多分一群，樹會多一個不存在的節點；少分一群，兩個真的 clone 被合成一個節點，它們之間的親子關係也跟著消失。"))


def speed(bk):
    bk.chapter("speed", "突變的速度",
               "突變數常被當成時鐘。這一章看這個時鐘有多準：正常細胞走得穩，腫瘤裡可能變快、爆發，也不一定跟著分裂次數走。")

    # 9.1 Normal cells: about one or two new mutations per division.
    s = S("speed-1", 800, 260)
    s.text(400, 28, "一個細胞傳下去，每分裂一次，多一兩個新突變", "h", "middle")
    xs = [90, 245, 400, 555, 710]
    for i, x in enumerate(xs):
        s.cell(x, 110, 34, "normal")
        if i:
            for k in range(i):
                per = min(i - (k // 3) * 3, 3)
                s.star(x + ((k % 3) - (per - 1) / 2) * 21, 110 - (10 if i > 3 else 0) + (k // 3) * 20, 8)
        s.text(x, 170, f"{i} 個", "n", "middle")
        if i:
            s.arrow(xs[i - 1] + 40, 110, x - 40, 110, c="line2", sw=2.5)
    s.text(400, 206, "分裂次數 →", "s", "middle")
    s.rect(40, 222, 720, 30, "panel", r=6)
    s.text(400, 243, "圖中每次 +1 是教學用的數字。", "s", "middle")
    bk.fig(s, "正常細胞：突變一個一個加上去", "正常細胞每分裂一次，大約多一兩個新突變，所以突變數可以當成粗略的時鐘。",
           "「每次分裂多幾個」和「每年多幾個」是兩種不同的時鐘。不分裂的細胞也會累積突變（見 9.3）。",
           "正常血液：胚胎期每次分裂約 1–2 個突變。另一篇用模型估計，正常造血細胞每次分裂約 1.1–1.4 個。人類腸的細胞每年約多 47 個。都不是 long read 資料。", "確定", ("E3-05", "E3-18", "E3-08"))

    # 9.2 Tumors: the clock may run faster or burst.
    s = S("speed-2", 800, 330)
    s.text(400, 26, "同樣經過 6 次分裂，三種腫瘤細胞累積的突變數", "h", "middle")
    rows_ = [("穩定", [1, 2, 3, 4, 5, 6], "c1"), ("變快", [3, 6, 9, 12, 15, 18], "c2"), ("爆發", [1, 2, 14, 15, 16, 17], "c3")]
    for r, (name, counts, col) in enumerate(rows_):
        y = 82 + r * 80
        s.text(60, y + 6, name, "b", "middle")
        for i, n in enumerate(counts):
            x = 150 + i * 105
            hot = name == "爆發" and i == 2
            s.cell(x, y, 26, col)
            s.text(x, y + 6, str(n), "b", "middle", "on")
            if i:
                s.arrow(x - 79, y, x - 30, y, c="line2", sw=2, head=7)
            if hot:
                s.circle(x, y, 33, None, "mut", 3)
    s.text(150 + 2 * 105, 312, "一次多了 12 個", "s", "middle")
    s.text(700, 312, "細胞裡的數字 = 累積突變數", "s", "end")
    bk.fig(s, "腫瘤裡的時鐘：可能變快，也可能爆發", "腫瘤細胞的突變速度不一定和正常細胞一樣。有的整體變快，有的平常正常、某一段時間突然多出一大批。",
           "穩定、變快、爆發三種都有人看到，比例依癌別而定。所以用突變數推算腫瘤的實際時間，誤差可能很大。",
           "模型估計腫瘤每次分裂的突變率比正常高 4–100 倍。PCAWG 的 CpG>TpG 突變在癌中上升 1–10 倍。POLE 腫瘤有中段爆發。腎細胞癌（ccRCC）的資料則和固定速率相容。都不是 long read 資料。", "還在爭論", ("E3-18", "E3-03", "E3-14", "E3-04"))

    # 9.3 Mutation count is not division count.
    s = S("speed-3", 800, 330)  # star counts are teaching numbers
    s.text(200, 26, "分裂很多次的血球", "h", "middle")
    s.text(600, 26, "從不分裂的神經細胞", "h", "middle")
    s.cell(200, 66, 14, "normal")
    lv = [(200,), (140, 260), (110, 170, 230, 290), (95, 125, 155, 185, 215, 245, 275, 305)]
    for d in range(1, 4):
        for i, x in enumerate(lv[d]):
            px = lv[d - 1][i // 2]
            s.line(px, 66 + (d - 1) * 48 + 12, x, 66 + d * 48 - 12, "line2", 1.5)
            s.cell(x, 66 + d * 48, 12 if d < 3 else 10, "normal")
    s.line(185, 222, 200, 236, "line2", 1.5)
    s.cell(200, 266, 30, "normal")
    for k in range(5):
        s.star(182 + (k % 3) * 18, 258 + (k // 3) * 18, 7)
    s.text(200, 314, "挑其中一顆：5 個突變", "s", "middle")
    s.cell(600, 160, 46, "normal")
    for k in range(5):
        s.star(570 + (k % 3) * 30, 148 + (k // 3) * 26, 9)
    s.text(600, 236, "不分裂，", "s", "middle")
    s.text(600, 256, "突變還是隨年齡增加", "s", "middle")
    s.text(600, 314, "同樣年紀：也是 5 個突變", "s", "middle")
    s.line(400, 40, 400, 310, "line", 1.5, True)
    bk.fig(s, "突變數不等於分裂次數", "突變不只在複製 DNA 時出錯才產生，DNA 本身也會慢慢受損。所以分裂很多次和幾乎不分裂的細胞，突變數可能差不多。",
           "把「突變數」直接換成「分裂了幾次」或「經過幾年」都需要額外假設。只看一條譜系的突變數，也分不開「每次分裂多幾個」和「有多少細胞活下來」。",
           "正常組織研究：分化後的血球分裂次數比幹細胞多，突變量卻差不多；神經細胞不分裂，也以固定速率累積（這篇只讀到摘要）。都不是 long read 資料。", "還在爭論", ("E3-07", "E3-18"))

    # 9.4 Cell lines keep mutating in the dish.
    s = S("speed-4", 800, 330)
    def dish(cx, title, stars_each):
        s.circle(cx, 150, 104, "panel", "line2", 2)
        s.text(cx, 30, title, "h", "middle")
        for i, (dx, dy) in enumerate([(-50, -40), (0, -50), (50, -40), (-55, 10), (0, 0), (55, 10), (-30, 55), (30, 55)]):
            s.cell(cx + dx, 150 + dy, 20, "c1", stars_each[i % len(stars_each)])
    dish(170, "第 0 天：一顆細胞長出的一盤", [("mut",)])
    dish(630, "約 4 個月後：再挑一顆細胞", [("mut", "star2", "star2")])
    s.arrow(300, 150, 500, 150, sw=3)
    s.text(400, 132, "在培養皿裡繼代", "s", "middle")
    s.text(400, 178, "每天約多 10–21 個", "b", "middle")
    s.rect(40, 270, 720, 46, "panel", r=8)
    s.star(70, 293, 8); s.text(84, 298, "原本就有", "s")
    s.star(190, 293, 8, "star2"); s.text(204, 298, "培養時新出現的（圖中只畫兩顆代表上千個）", "s")
    bk.fig(s, "培養皿裡的細胞株也在演化", "細胞株離開病人以後，突變還會繼續累積。科學家先從一盤細胞挑出一顆養大，幾個月後再挑一顆定序，就能數出這段時間多了多少突變。",
           "細胞株不是凍結的病人腫瘤。它的突變一部分來自病人體內，一部分是在培養中才出現，目前通常分不開。",
           "三株 HR 缺陷型乳癌細胞株（HCC38、MDA-MB-436、AU565），約 100–150 天多出約 1,300–2,800 個 SNV，相當於每天約 10–21 個（由補充表的天數和突變數相除）。這不是 long read 資料。", "確定", ("E10-01",))

    # 9.5 Bursts in a dish: same time, very different counts.
    s = S("speed-5", 800, 300)
    s.text(400, 26, "同一株細胞（BT-474）的兩顆後代，都養了 116 天", "h", "middle")
    for cx, n, apo, title in [(220, 663, 136, "後代 A1a"), (580, 2400, 1913, "後代 B1a")]:
        s.text(cx, 64, title, "b", "middle")
        s.cell(cx, 140, 56, "c1")
        s.text(cx, 132, f"新增 {n:,} 個", "b", "middle", "on")
        s.text(cx, 154, "SNV", "s", "middle", "on")
        frac = apo / n
        s.rect(cx - 120, 216, 240, 22, "panel2", r=3)
        s.rect(cx - 120, 216, 240 * frac, 22, "c3", r=3)
        s.text(cx, 262, f"其中 APOBEC 類約 {apo:,} 個（{frac:.0%}）", "s", "middle")
    s.text(400, 290, "金色長條：APOBEC 類突變（SBS2、SBS13）占新增突變的比例", "s", "middle")
    bk.fig(s, "同樣的時間，突變數差好幾倍", "同一株細胞的兩顆後代，養了一樣久，新增突變卻差了三倍多。多出來的大部分是 APOBEC 類。APOBEC 是細胞裡會改寫 DNA 的酵素，它會一陣一陣地活躍。",
           "所以就算時間相同，兩條樹枝上的突變數也可能差很多。樹枝長短不一定代表經過的時間長短。",
           "數字來自 Petljak 2019 補充表的突變數和 signature 分解（本 repo 重新讀表）。作者的結論是 APOBEC 突變在細胞株中呈間歇性爆發。這不是 long read 資料。", "確定", ("E10-01",))

    # 9.6 Tree tools do not read a clock.
    s = S("speed-6", 800, 330)
    s.text(200, 26, "真實歷史：有時間", "h", "middle")
    s.text(600, 26, "建樹軟體看到的：只有每群幾個突變", "h", "middle")
    s.arrow(40, 60, 40, 290, c="line2", sw=2)
    s.text(52, 66, "時間", "s")
    s.line(200, 60, 200, 140, "c1", 6)
    s.line(200, 140, 110, 280, "c2", 4); s.line(200, 140, 300, 200, "c3", 4)
    tree_node(s, 200, 60, "", "normal", 10)
    tree_node(s, 200, 140, "", "c1", 14); tree_node(s, 110, 280, "", "c2", 14); tree_node(s, 300, 200, "", "c3", 14)
    s.text(120, 214, "很久", "s", "end"); s.text(268, 160, "不久", "s", "start")
    s.line(400, 40, 400, 310, "line", 1.5, True)
    tree_node(s, 600, 76, "", "c1", 26); s.text(640, 82, "3,000 個", "n")
    s.line(600, 102, 520, 190, "line2", 2.5); s.line(600, 102, 680, 190, "line2", 2.5)
    tree_node(s, 520, 210, "", "c2", 22); s.text(520, 256, "800 個", "n", "middle")
    tree_node(s, 680, 210, "", "c3", 22); s.text(680, 256, "900 個", "n", "middle")
    s.text(600, 296, "線一樣長；沒有時間軸", "s", "middle")
    bk.fig(s, "建樹軟體不讀時鐘", "常見的建樹軟體只用每一群有多少突變、每一群佔多少比例來排樹，不把突變數換算成時間。所以它們畫出的樹，線長通常不代表時間。",
           "突變數仍然影響建樹：一群裡的突變越少，越難被分成一群，也越難放對位置。速度影響的是「好不好重建」，不是規則本身。",
           "本機程式：haploclone（PhyClone 的 Rust 版）的樹形先驗只看分了幾群、每群幾個突變；Pairtree 只用每群的比例。兩者都沒有突變速率或時間的參數。", None, ())


def build(bk):
    rules(bk); speed(bk)
