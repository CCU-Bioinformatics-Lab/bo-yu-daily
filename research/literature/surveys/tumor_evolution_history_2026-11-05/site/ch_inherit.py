"""Chapter: the haplotype of a SNV is passed down the tree.

Added 2026-12-01. Act 4, after "parents" (ch_b.py) and before "vafrate".
Same visual language as ch_a, ch_b, ch_c: cells are circles, a mutation is a red star, clones are green,
purple and gold, blue is the dad copy and orange the mom copy (the true copy). Observed labels HP1／HP2 use
the grey hap1／hap2 colors, because a label is not a parent. No HG008, no simulator, no meeting plans.
Every fact is checked against the paper; see verify_ch_inherit.md.
"""
from lib import S

DAD, MOM = "dad", "mom"


def pair(s, x, y, w, dad=(), mom=(), h=12, gap=17, dad_on=True, mom_on=True, sr=6.5):
    """Two homologous chromosomes: dad on top, mom below. dad/mom list star positions as fractions of w."""
    for on, c, yy, stars in ((dad_on, DAD, y, dad), (mom_on, MOM, y + gap, mom)):
        if on:
            s.bar(x, yy, w, c, h)
            for f in stars:
                s.star(x + f * w, yy, sr)
        else:
            s.bar(x, yy, w, "line2", h, dash=True)


def cell_pair(s, x, y, r, fill="c1", dad=(.35,), mom=()):
    """A cell with its two chromosome copies inside."""
    s.circle(x, y, r, fill, "cellline", 1.5, op=.35)
    s.circle(x, y, r, None, "cellline", 1.5)
    w = r * 1.3
    pair(s, x - w / 2, y - 8, w, dad, mom, h=10, gap=16, sr=6)


def node(s, x, y, label, fill, r=15):
    s.circle(x, y, r, fill, "cellline", 1.5)
    s.text(x, y + 5, label, "b", "middle", "on")


def read(s, x1, x2, y, copy, h=16):
    """A long read from one chromosome copy: grey body, colored edge for the true copy."""
    s.rect(x1, y, x2 - x1, h, "read", copy, r=5, sw=2)


def ok_mark(s, x, y):
    s.path(f"M{x - 7} {y} L{x - 2} {y + 5} L{x + 8} {y - 6}", "stok", 3)


def fig_divide(bk):
    s = S("inherit-1", 800, 350)
    s.text(400, 24, "藍＝爸爸那條，橘＝媽媽那條（細胞裡真正的那一份）", "s", "middle")
    g0 = (110, 175)
    g1 = [(345, 110), (345, 245)]
    g2 = [(575, 68), (575, 143), (575, 218), (575, 293)]
    cell_pair(s, *g0, 56)
    for p in g1:
        s.arrow(g0[0] + 60, g0[1] + (p[1] - g0[1]) * .35, p[0] - 52, p[1], c="ink2", sw=2)
        cell_pair(s, *p, 46)
    for i, p in enumerate(g2):
        par = g1[i // 2]
        s.arrow(par[0] + 50, par[1] + (p[1] - par[1]) * .3, p[0] - 38, p[1], c="ink2", sw=2)
        cell_pair(s, *p, 33)
    s.text(110, 252, "一個 SNV 落在", "s", "middle")
    s.text(110, 271, "爸爸那條", "s", "middle")
    s.text(228, 160, "分裂", "s", "middle")
    s.text(460, 182, "再分裂", "s", "middle")
    s.lines(705, 150, ["4 個後代", "星都在", "藍色那條"], "t", "middle", 22)
    bk.fig(s, "星黏在那一條上", "一個 SNV 只改到兩條中的一條。細胞分裂前，DNA 會整條複製；這顆星跟著它所在的那條一起被複製、一起分給後代。所以後代不會重新抽一次爸爸或媽媽。",
           "以為每個後代細胞會各自重新決定 SNV 在哪一條。不會：同一個 SNV 在所有後代裡都在同一條上，除非那一段之後掉了、被複製或被覆蓋（圖 {inherit:6}）。",
           "Conbase（2019，單細胞方法）寫明：真的體細胞 SNV「預期只出現在爸爸或媽媽其中一條 allele 上」。Scuphr（2024，譜系樹方法）的模型也假設：突變綁在一條 allele 上，「這條邊下面的所有細胞都繼承這個突變」。兩者是方法的前提，不是量測結果。",
           None, ("HT-04", "HT-06"))


def fig_tree(bk):
    s = S("inherit-2", 800, 420)
    root, A, B, C = (400, 40), (400, 130), (220, 250), (580, 250)
    s.circle(*root, 11, "normal", "cellline")
    s.text(420, 45, "正常細胞", "s")
    s.line(*root, *A, "c1", 5)
    s.line(*A, *B, "c2", 4)
    s.line(*A, *C, "c3", 4)
    s.star(400, 86, 9); s.text(414, 91, "a", "b")
    s.star(310, 190, 9); s.text(296, 186, "b", "b", "end")
    s.star(490, 190, 9); s.text(504, 186, "c", "b")
    node(s, *A, "A", "c1"); node(s, *B, "B", "c2"); node(s, *C, "C", "c3")
    pair(s, 450, 124, 130, dad=(.3,))
    s.text(515, 166, "A：a 在藍色", "s", "middle")
    pair(s, 155, 292, 130, dad=(.3,), mom=(.62,))
    s.text(220, 336, "B：b 在橘色", "s", "middle")
    s.text(220, 356, "和 a 不同條（trans）", "s", "middle")
    pair(s, 515, 292, 130, dad=(.3, .75))
    s.text(580, 336, "C：c 在藍色", "s", "middle")
    s.text(580, 356, "和 a 同一條（cis）", "s", "middle")
    s.text(400, 400, "a 在 A、B、C 都留在藍色那條；新的 b、c 各自落在一條", "t", "middle")
    bk.fig(s, "樹上每個後代，都在同一條帶著祖先的星", "樹幹的 a 落在藍色那條。B、C 從 A 分出來，所以都在藍色那條帶著 a。它們自己的新突變 b、c，可能和 a 同一條（cis），也可能不同條（trans）。",
           "以為子 clone 的新 SNV 會跟著祖先選同一條。上一章說過，新 SNV 落在哪一條，常假設是各自獨立、大約各半；但「獨立」還沒有人完整驗證過。這張圖的 b、c 位置是示意。",
           "Scuphr 的模擬資料就是這樣產生的：「突變位點依照它在細胞譜系樹上的位置被共有」。這是照前提產生的資料，不是檢驗。作者也寫：在癌症裡，這個前提「可能因為片段刪除而被打破」。",
           None, ("HT-06",))


def fig_cis_read(bk):
    s = S("inherit-3", 800, 420)
    xs, xa, xb = 200, 330, 470
    s.bar(150, 40, 410, "read", 8)
    s.text(150, 24, "同一段染色體（約數 kb）", "s")
    for x, lab in ((xs, "SNP"), (xa, "a"), (xb, "b")):
        s.line(x, 50, x, 330, "line2", 1, True)
    s.text(xs, 70, "SNP", "s", "middle"); s.text(xa, 70, "a（較早）", "s", "middle"); s.text(xb, 70, "b（較晚）", "s", "middle")
    rows = [(DAD, "A", 1, 1), (DAD, "A", 1, 1), (DAD, "A", 1, 0), (DAD, "A", 1, 0), (DAD, "A", 1, 0),
            (MOM, "G", 0, 0), (MOM, "G", 0, 0), (MOM, "G", 0, 0)]
    for i, (c, letter, ha, hb) in enumerate(rows):
        y = 84 + i * 30
        x1 = 160 + (i * 13) % 30
        read(s, x1, x1 + 380, y, c)
        s.text(xs, y + 13, letter, "b", "middle")
        if ha:
            s.star(xa, y + 8, 7.5)
        if hb:
            s.star(xb, y + 8, 7.5)
    s.text(140, 160, "藍色那條", "s", "end")
    s.text(140, 268, "橘色那條", "s", "end")
    s.rect(595, 84, 195, 232, "panel", r=8)
    s.text(692, 108, "read 上的組合", "h", "middle")
    for i, (lab, ok) in enumerate([("a ＋ b", 1), ("只有 a", 1), ("都沒有", 1), ("只有 b", 0)]):
        y = 146 + i * 38
        s.text(650, y + 5, lab, "t", "middle")
        if ok:
            ok_mark(s, 740, y)
        else:
            s.xmark(740, y, 7, "mut", 3)
    s.text(692, 300, "沒有「只有 b」", "s", "middle")
    s.text(400, 360, "b 只出現在帶 a 的 read 上 → b 是在帶 a 的細胞裡才發生的", "t", "middle")
    s.text(400, 386, "示意：read 數是假的；SNP 字母用來把 read 分回兩條", "s", "middle")
    bk.fig(s, "一條 read 同時看到祖先和後代", "a 和 b 在同一條、而且夠近時，一條 long read 能同時蓋到兩個位置。b 只出現在帶 a 的 read 上，從來沒有單獨出現，就表示 b 比 a 晚、發生在帶 a 的細胞裡。",
           "這個推論要先假設同一個位置只突變一次。在高突變的腫瘤裡會被騙：PCAWG 黑色素瘤中，二倍體區的這種 cis 成對，中位數 67% 其實是兩條各自突變（圖 {inherit:8}），不能拿來排先後。",
           "B04（Sakamoto 2022，20 例肺癌，ONT）：平均每例 69 對（範圍 0–649）突變能直接用單條 long read 排出先後。例子是相距約 1.5 kb 的 NKAIN4（VAF 0.42）和 BIRC7（VAF 0.25）。作者另用 short read 的 clone 分析確認，44 對被分到不同 clone。",
           None, ("B04", "P04"))


def fig_trans(bk):
    s = S("inherit-4", 800, 380)
    xa, xb = 300, 420
    s.text(220, 26, "a、b 在不同條（trans）", "h", "middle")
    s.line(xa, 40, xa, 270, "line2", 1, True); s.line(xb, 40, xb, 270, "line2", 1, True)
    s.text(xa, 54, "a", "b", "middle"); s.text(xb, 54, "b", "b", "middle")
    rows = [(DAD, 1, 0)] * 3 + [(MOM, 0, 1)] * 2 + [(MOM, 0, 0)] * 2
    for i, (c, ha, hb) in enumerate(rows):
        y = 66 + i * 29
        x1 = 120 + (i * 17) % 40
        read(s, x1, x1 + 330, y, c)
        if ha:
            s.star(xa, y + 8, 7.5)
        if hb:
            s.star(xb, y + 8, 7.5)
    s.text(110, 110, "藍色", "s", "end"); s.text(110, 212, "橘色", "s", "end")
    s.text(260, 300, "沒有一條 read 同時帶 a 和 b", "t", "middle")
    s.text(260, 322, "→ read 只說「不同條」，說不出誰先誰後", "s", "middle")
    # Right: the order has to come from somewhere else.
    s.rect(540, 40, 250, 300, "panel", r=8)
    s.text(665, 64, "先後要靠別的證據", "h", "middle")
    root, A, B = (665, 92), (665, 160), (665, 240)
    s.circle(*root, 9, "normal", "cellline")
    s.line(*root, *A, "c1", 5); s.line(*A, *B, "c2", 4)
    s.star(665, 126, 8); s.text(679, 131, "a：truncal", "s")
    s.star(665, 200, 8); s.text(679, 205, "b：subclonal", "s")
    node(s, *A, "", "c1", 12); node(s, *B, "", "c2", 12)
    s.text(665, 284, "例：單細胞建的樹", "s", "middle")
    s.text(665, 304, "或 CCF 的大小", "s", "middle")
    bk.fig(s, "不同條的兩顆，read 排不出先後", "a、b 在不同條時，帶 a 的 read 和帶 b 的 read 是兩群，沒有一條同時帶兩個。read 只能告訴你「不同條」，先後要靠單細胞樹或 CCF。",
           "以為 long read 能替所有成對突變排先後。只有同一條、而且距離在一條 read 內的才行。",
           "S23（Steemers 2026，Burkitt lymphoma，PTA 單細胞＋Illumina 15×）：樹是用單細胞建的（CellPhy）。read-based phasing 顯示 truncal 的 P2RY8 p.V178A 和 subclonal 的 p.D177N 在不同 allele（trans）；另一位病人 ID3 的 truncal p.D43G 和兩個 subclonal 突變也是 trans。作者解讀為同一基因兩份都被打壞的選擇壓力。另有 3 對因為距離太遠無法定相。只有 2 位病人、受選擇的 driver 位點。",
           None, ("S23",))


def fig_blocks(bk):
    s = S("inherit-5", 800, 420)
    rows = [("樣本 1", 92, [(120, 330, False), (345, 520, False), (535, 760, False)]),
            ("樣本 2", 222, [(120, 300, True), (315, 560, False), (575, 760, True)])]
    for name, y, blocks in rows:
        s.text(20, y + 14, name, "h")
        for i, (x1, x2, flip) in enumerate(blocks):
            top, bot = (MOM, DAD) if flip else (DAD, MOM)
            s.bar(x1, y, x2 - x1, "hap1", 18)
            s.bar(x1, y + 26, x2 - x1, "hap2", 18)
            # the true copy, as a thin colored edge under each bar
            s.line(x1 + 8, y + 11, x2 - 8, y + 11, top, 3)
            s.line(x1 + 8, y + 37, x2 - 8, y + 37, bot, 3)
            if i == 0:
                s.text(x1 + 6, y - 14, "HP1", "s"); s.text(x1 + 6, y + 56, "HP2", "s")
                for xl, (ld, lm) in ((165, ("A", "G")), (280, ("C", "T"))):
                    s.text(xl, y + 5, ld if not flip else lm, "b", "middle", "on")
                    s.text(xl, y + 31, lm if not flip else ld, "b", "middle")
                s.star(222, y + (26 if flip else 0), 8)
            if i == 2:
                s.star(640, y + (26 if flip else 0), 8)
    s.text(222, 80, "a", "b", "middle"); s.text(640, 80, "b", "b", "middle")
    # The question mark between a and b.
    s.path("M238 76 Q430 30 626 76", "line2", 2, dash=True)
    s.text(430, 46, "？", "big", "middle")
    # Align by shared germline letters.
    for xl in (165, 280):
        s.line(xl, 154, xl, 210, "ink2", 1.5, True)
    s.text(360, 182, "用兩邊共同的 germline SNP 對齊", "s")
    s.text(400, 300, "細邊顏色是真正的那一份（實際上看不到）；灰色 HP1／HP2 是每個 block 自己取的名字", "s", "middle")
    s.text(400, 330, "① a：樣本 1 叫 HP1，樣本 2 叫 HP2。兩邊都是帶 A、C 的那條 → 同一條", "t", "middle")
    s.text(400, 356, "② a 和 b 在不同 block：中間接不起來，不知道是 cis 還是 trans", "t", "middle")
    s.text(400, 382, "③ block 的邊界在兩個樣本也不同", "t", "middle")
    bk.fig(s, "跨樣本、跨 block 比 HP，要先對齊", "每個 phase block 各自決定哪條叫 HP1。同一顆星在兩個樣本可能一個叫 HP1、一個叫 HP2。要比，得先用兩邊共同的 germline SNP 把 block 轉到同一個方向。不同 block 之間則接不起來。",
           "看到兩個樣本的 HP 標籤不同，就以為突變換到另一條。多半只是編號不同。反過來，標籤相同也要先確認 block 已經對齊。",
           "Foltz 2024（多發性骨髓瘤，linked read，初診與復發）：NRAS G13R 在初診定相到 Haplotype 2、在復發定相到 Haplotype 1；作者寫「haplotype 的編號是任意的，這種差異沒有意義」。Refphase 2023（99 個腫瘤、336 個樣本，short read 多區域）利用「同一病人的 germline 相位在各樣本間不變」，把各樣本對到同一套 haplotype。",
           None, ("HT-09", "HT-07"))


def fig_loh(bk):
    s = S("inherit-6", 800, 400)
    top = (330, 40)
    pair(s, top[0], top[1], 140, dad=(.4,))
    s.text(400, 92, "祖先：a 在藍色那條", "s", "middle")
    panels = [(20, "刪除", "a 消失"), (215, "整臂 UPD：留橘", "a 消失"), (410, "整臂 UPD：留藍", "a 變兩份"), (605, "基因轉換", "a 變兩份")]
    for i, (x, title, res) in enumerate(panels):
        cx = x + 87
        s.line(400, 104, cx, 160, "line2", 1.5)
        s.rect(x, 162, 175, 190, "panel", r=8)
        s.text(cx, 186, title, "h", "middle")
        bx, by, w = x + 20, 222, 135
        if i == 0:
            s.bar(bx, by, w * .25, DAD, 12)
            s.bar(bx + w * .25, by, w * .75, "line2", 12, dash=True)
            s.bar(bx, by + 17, w, MOM, 12)
        elif i == 1:
            s.bar(bx, by, w * .25, DAD, 12); s.bar(bx + w * .25, by, w * .75, MOM, 12)
            s.bar(bx, by + 17, w, MOM, 12)
        elif i == 2:
            pair(s, bx, by, w, dad=(.4,))
            s.bar(bx, by + 17, w * .25, MOM, 12); s.bar(bx + w * .25, by + 17, w * .75, DAD, 12); s.star(bx + .4 * w, by + 17, 6.5)
        else:
            pair(s, bx, by, w, dad=(.4,))
            s.rect(bx + .4 * w - 10, by + 17 - 6, 20, 12, DAD, r=3); s.star(bx + .4 * w, by + 17, 6.5)
        s.text(cx, 278, res, "b", "middle")
        sub = {0: ["藍的那段不見"], 1: ["藍的那段換成", "橘的複製"], 2: ["橘的那段換成", "藍的複製"], 3: ["一小段（約", "200–1000 bp）被抄過去"]}[i]
        s.lines(cx, 304, sub, "s", "middle", 19)
    s.text(400, 380, "a 不會變成「在橘色那條的單一份」：它是消失，或變成兩份", "t", "middle")
    bk.fig(s, "打破規則：那一條掉了、被蓋掉、被抄過去", "後代會失去祖先的星，或讓它變兩份。原因是整段 DNA 的改變：刪除、整臂被另一條的複製取代（UPD），或一小段被另一條抄過去（基因轉換）。除了刪除，其他幾種的總拷貝數都不變。",
           "這些數字是取樣時累積的比例，不是每次分裂的機率。人類體細胞每次分裂發生有絲分裂重組的速率，在本站 2026-11-20 的文獻調查（PubMed 與網頁搜尋）中沒找到。最下面那句是推論：這三種機制都不會把 a 搬到另一條、留成單一份。",
           "Takahashi 2022（TCGA 全外顯子資料，short read）：兩條都在、各一份的區域裡，133 萬個體細胞突變中有 4,978 個（0.38%）有基因轉換的強證據；作者把 0.38% 當成一個位置一生中發生基因轉換的機率估計。基因轉換占全部 LOH 突變的 14.8%。Nichols 2020（TCGA 33 種癌、9,686 個樣本）：平均 16% 的基因有 LOH，其中約 28% 是 copy-neutral；全基因組 LOH 比例的癌種中位數，從 45%（腺樣囊性癌）到 0.01%（甲狀腺癌）。",
           None, ("HT-03", "HT-05"))


def fig_mirror(bk):
    s = S("inherit-7", 800, 420)
    pair(s, 330, 40, 140, dad=(.4,))
    s.text(400, 92, "共同祖先：a 在藍色那條", "s", "middle")
    for cx, ndad, nmom, alt, vaf, fill in ((200, 2, 1, 4, "2/3", "c2"), (600, 1, 2, 2, "1/3", "c3")):
        s.line(400, 104, cx, 140, "line2", 1.5)
        s.circle(cx, 150, 10, fill, "cellline")
        y = 182
        for k in range(ndad):
            s.bar(cx - 80, y, 160, DAD, 12); s.star(cx - 80 + .4 * 160, y, 6.5); y += 17
        for k in range(nmom):
            s.bar(cx - 80, y, 160, MOM, 12); y += 17
        s.text(cx, 254, f"藍 {ndad} 份、橘 {nmom} 份", "s", "middle")
        for i in range(6):
            yy = 270 + i * 13
            s.rect(cx - 70, yy, 140, 8, "panel3", r=3)
            if i < alt:
                s.star(cx - 70 + .4 * 140, yy + 4, 5)
        s.text(cx, 364, f"a 的 VAF ≈ {vaf}", "b", "middle")
    s.text(400, 300, "↔", "big", "middle")
    s.text(400, 400, "同一顆 a 在兩群對調；如果 a 換過條，兩群就不會剛好相反", "t", "middle")
    bk.fig(s, "間接證據：兩群的拷貝數相反，VAF 就對調", "兩個兄弟 clone 的拷貝數剛好相反：一群藍色那條比較多，另一群橘色那條比較多。a 一直在藍色那條上，所以多藍的那群 VAF 高、多橘的那群 VAF 低。這種對調在真實腫瘤的單細胞資料裡看得到。",
           "這不是直接量到 a 在哪一條：HP 是從 VAF 推回來的。兩條各一份的區域，兩群的 VAF 都是 1/2，看不出任何東西。作者把「SNV 固定在一條」當成前提，拿來檢查 copy number 的定相，不是拿來檢驗這個前提。比的是兩個兄弟群，不是祖先和後代。",
           "CHISEL（Zaccaria 2021，乳癌病人 S0，約 1 萬顆單細胞，short read）：chr2 上兩群各丟了不同 haplotype；WGD 前就有的 SNV，restricted VAF 是 ≈0.33 或 ≈0.67，在兩個分支各出現一種。B03（Funnell 2022，SIGNALS）：平行的 copy number 事件區域內，突變的「VAF 分布在兩個預期值之間對調，取決於 allele 組成」。圖中份數與 read 數是示意。",
           None, ("HT-02", "B03"))


def fig_second_hit(bk):
    s = S("inherit-8", 800, 380)
    # Left: two steps in time.
    pair(s, 40, 64, 160, dad=(.5,))
    s.text(120, 36, "先：a 落在藍色", "s", "middle")
    s.arrow(215, 72, 265, 72, c="ink2", sw=2)
    pair(s, 280, 64, 160, dad=(.5,), mom=(.5,))
    s.text(360, 36, "後：同一個位置，橘色也突變", "s", "middle")
    # Reads from both copies carry the alt base.
    xs, xa = 150, 300
    s.line(xa, 120, xa, 290, "line2", 1, True)
    s.text(xa, 134, "a 的位置", "s", "middle")
    for i, (c, letter) in enumerate([(DAD, "A")] * 3 + [(MOM, "G")] * 3):
        y = 146 + i * 24
        read(s, 100, 420, y, c, 14)
        s.text(xs, y + 12, letter, "b", "middle")
        s.star(xa, y + 7, 6.5)
    s.text(260, 318, "兩條的 read 都帶 alt", "t", "middle")
    s.text(260, 340, "→ 不是繼承，而是第二次獨立突變", "s", "middle")
    s.rect(480, 40, 310, 300, "panel", r=8)
    s.text(635, 66, "軟體會怎麼誤會", "h", "middle")
    s.lines(635, 104, ["VAF 變高，", "看起來像那一段", "多了一份"], "t", "middle", 22)
    s.lines(635, 200, ["和附近突變成對看時，", "用 read 排先後", "會排錯"], "t", "middle", 22)
    s.text(635, 300, "同位置、不同 alt 也會發生", "s", "middle")
    bk.fig(s, "打破規則：同一個位置被打第二次", "通常假設一個位置一生只突變一次。但兩條同源染色體可以在同一個位置各自突變。這時 a 不再只在一條上。",
           "以為這種事少到可以忽略。整體上確實少，但集中在突變很多的腫瘤；兩個超高突變的大腸癌，各有約 8,000 個這種平行突變。在黑色素瘤裡，它會讓用 read 排先後的成對突變大多失效（圖 {inherit:3}）。",
           "P04（Demeulemeester 2022，PCAWG 2,658 個 WGS 腫瘤，short read）：在 559 個樣本（21%）找到同位置的雙等位突變，共 12,937 個相同 alt（parallel）、5,330 個不同 alt（divergent）和 14 個雙核苷酸。作者結論：在多樣本或單細胞層級，「一個位置只突變一次」在多數腫瘤站不住。",
           None, ("P04",))


def fig_evidence(bk):
    s = S("inherit-9", 800, 400)
    s.rect(10, 10, 380, 340, "paper", "line", r=10)
    s.rect(410, 10, 380, 340, "paper", "line", r=10)
    s.text(200, 38, "直接看到（正常 T 細胞）", "h", "middle")
    s.text(600, 38, "當成過濾條件（多數方法）", "h", "middle")
    for i, name in enumerate(("A1", "A2")):
        y = 80 + i * 110
        s.circle(52, y + 20, 24, "c1", "cellline", 1.5, op=.35); s.circle(52, y + 20, 24, None, "cellline", 1.5)
        s.text(52, y + 25, name, "b", "middle")
        read(s, 92, 370, y + 10, DAD, 20)
        for x, l in ((130, "T"), (190, "A"), (330, "C")):
            s.text(x, y + 25, l, "b", "middle")
        s.star(260, y + 20, 8)
    s.text(200, 70, "同一個 clone 的兩顆細胞", "s", "middle")
    s.lines(200, 270, ["兩顆細胞的突變都連在", "同一組鄰近 SNP 上（同一條）"], "t", "middle", 21)
    s.text(200, 326, "單一例、正常組織、沒有一致率", "s", "middle")
    # Right: a filter.
    s.rect(440, 70, 320, 34, "panel2", r=6)
    s.text(600, 92, "每個候選突變：和鄰近 SNP 一致嗎？", "t", "middle")
    s.arrow(530, 108, 500, 156, c="ink2", sw=2)
    s.arrow(670, 108, 700, 156, c="ink2", sw=2)
    s.rect(430, 160, 150, 70, "panel", r=6); s.text(505, 188, "一致", "b", "middle"); s.text(505, 212, "→ 留下", "s", "middle")
    s.rect(620, 160, 150, 70, "panel", r=6); s.text(695, 188, "不一致", "b", "middle"); s.text(695, 212, "→ 丟掉", "s", "middle")
    s.lines(600, 270, ["丟掉多少，原文沒有報告", "→ 算不出「換條」有多常見"], "t", "middle", 21)
    s.text(600, 326, "能定相的突變本來就少", "s", "middle")
    s.text(400, 382, "兩種都和「星黏在那一條上」相容，但都不是在腫瘤上的檢驗", "t", "middle")
    bk.fig(s, "現在的證據長什麼樣子", "左邊是少數直接看到的例子：正常 T 細胞，兩顆同 clone 細胞的突變都在同一條。右邊是常見作法：方法直接把「突變和鄰近 SNP 一致」當成篩選條件。",
           "以為「方法都這樣做」就等於「已經驗證過」。被篩掉的突變沒有統計，所以違反的比例不知道。",
           "Hård 2023（PacBio 單細胞 WGS，人類 CD8+ T 細胞）：A1、A2 兩顆細胞的 SORL1 內含子 C>G「連在附近幾個 SNV 上」，bulk 和另一個 clone 沒有。Kester 2022（大腸癌 organoid 單細胞 WGS）：體細胞突變和鄰近 germline SNV 的相位要在至少 95% 的細胞一致，「否則丟掉」。PTATO 2023（PTA 單細胞，short read）：只有 10%–27% 的突變能連到有資訊的 germline SNV。",
           None, ("HT-01", "HT-08", "HT-10"))


def fig_summary(bk):
    s = S("inherit-10", 800, 440)
    rows = [("①", "一個 SNV 只落在一條", "強：方法與資料都這樣用", "例外：同位置第二次突變", "ok"),
            ("②", "後代在同一條繼承它", "腫瘤 long read 直接檢驗：調查範圍內沒找到", "間接：VAF 對調；直接：正常 T 細胞一例", "gap"),
            ("③", "沒有 CNA／LOH 時很少被打破", "中：兩條各一份區 0.38%（一生累積）", "每次分裂的速率：沒找到", "dis"),
            ("④", "新 SNV 落兩條各半、彼此獨立", "平均：有支持", "獨立：沒有完整驗證（上一章）", "dis")]
    names = {"ok": "確定", "dis": "還在爭論", "gap": "還不知道"}
    colors = {"ok": "stok", "dis": "stdis", "gap": "stgap"}
    s.text(400, 26, "把 HP 加在樹上，用到四個假設", "h", "middle")
    for i, (no, claim, a, b, st) in enumerate(rows):
        y = 48 + i * 92
        s.rect(10, y, 780, 82, "panel", r=8)
        s.text(30, y + 32, no, "big")
        # A small drawing per row.
        dx = 70
        if i == 0:
            pair(s, dx, y + 28, 90, dad=(.5,))
        elif i == 1:
            s.circle(dx + 12, y + 30, 8, "c1", "cellline"); s.line(dx + 12, y + 38, dx + 12, y + 50, "line2", 2)
            s.bar(dx + 30, y + 30, 60, DAD, 10); s.star(dx + 50, y + 30, 5.5)
            s.bar(dx + 30, y + 58, 60, DAD, 10); s.star(dx + 50, y + 58, 5.5)
            s.circle(dx + 12, y + 58, 8, "c2", "cellline")
        elif i == 2:
            s.bar(dx, y + 28, 90, DAD, 12); s.star(dx + 45, y + 28, 6)
            s.bar(dx, y + 45, 90, MOM, 12)
            s.rect(dx + 35, y + 39, 20, 12, DAD, r=3); s.star(dx + 45, y + 45, 6)
        else:
            pair(s, dx, y + 28, 90, dad=(.2, .7), mom=(.45,))
        s.text(190, y + 30, claim, "b")
        s.text(190, y + 54, a, "s")
        s.text(190, y + 72, b, "s")
        s.rect(660, y + 26, 110, 30, colors[st], r=15)
        s.text(715, y + 46, names[st], "b", "middle", "on")
    s.text(400, 428, "標籤是整理時的判斷，不是領域的正式評等", "s", "middle")
    bk.fig(s, "四個假設，各知道多少", "把每個 SNV 的 HP 標在演化樹上，需要四個假設。第一個最穩；第二個在腫瘤 long read 上還沒有直接檢驗；第三、四個只有部分支持。",
           "以為「沒找到反例」就是「已經證明」。②的「沒找到」是指 2026-11-20 的文獻調查（Europe PMC 多組關鍵字，含 long read、單細胞 PTA、linked read）範圍內沒有找到在腫瘤上直接比祖先和後代 HP 的研究；不代表不存在。",
           "要直接檢驗②，需要同一個腫瘤的兩個以上 clone，而且每個 clone 的 SNV 都能連到 germline SNP。short read 單細胞只有 10%–27% 連得到；long read 腫瘤研究多半每人只有一個樣本。這是推論，用來說明為什麼還沒有人做。",
           "還不知道", ("HT-04", "P04", "HT-01", "HT-02", "B03", "HT-03", "HT-10"))


def build(bk):
    bk.chapter("inherit", "HP 跟著樹傳下去",
               "上一章看到：一個 SNV 落在兩條中的一條，而 HP1／HP2 只是 block 裡的組名。這一章把時間加進來：細胞一代一代分裂，長成一棵樹以後，這顆星會不會一直待在原來那條？什麼事會打破它？")
    fig_divide(bk); fig_tree(bk); fig_cis_read(bk); fig_trans(bk); fig_blocks(bk)
    fig_loh(bk); fig_mirror(bk); fig_second_hit(bk); fig_evidence(bk); fig_summary(bk)
