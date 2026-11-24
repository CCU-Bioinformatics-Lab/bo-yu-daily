"""Chapter: measuring the mutation rate from one bulk sample's VAF (Williams 2016) and its critique (Tarabichi 2018).

Added 2026-11-10. Every number is checked against the full texts; quotes and locations are in
../../mutation_rate_detection_2026-11-10/williams_verification.md. Teaching numbers (2, 4, 8, 16 cells)
are marked as such. Same visual language as the other chapters. No simulator decisions here.
"""
import math

from lib import S


def grid(s, cx, cy, cols, rows, r, gap, mutated):
    """Cells in a grid; cells whose (col, row) is in `mutated` carry the new mutation."""
    for j in range(rows):
        for i in range(cols):
            x = cx + (i - (cols - 1) / 2) * gap
            y = cy + (j - (rows - 1) / 2) * gap
            hit = (i, j) in mutated
            s.cell(x, y, r, "c2" if hit else "c1", ("mut",) if hit else ())


def build(bk):
    bk.chapter("vafrate", "從 VAF 量突變速度",
               "前面看過 VAF 直方圖。這一章看一個大膽的想法：只用一塊 bulk 樣本的 VAF，就量出腫瘤的突變速度。先從一個突變的一生講起，再看真實資料，最後看這個方法為什麼被批評。")

    # 1. A new mutation's share is fixed at birth when there is no selection.
    s = S("vafrate-1", 800, 310)
    s.text(400, 28, "一個新突變出現後，腫瘤繼續長大（沒有天擇）", "h", "middle")
    grid(s, 140, 130, 2, 2, 15, 36, {(0, 0)})
    grid(s, 400, 130, 4, 2, 15, 36, {(0, 0), (0, 1)})
    grid(s, 660, 130, 4, 4, 13, 31, {(0, 0), (0, 1), (1, 0), (1, 1)})
    s.arrow(195, 130, 320, 130, "每個細胞分裂一次", sw=2.5)
    s.arrow(480, 130, 585, 130, "再分裂一次", sw=2.5)
    for x, a in [(140, "1 ÷ 4"), (400, "2 ÷ 8"), (660, "4 ÷ 16")]:
        s.text(x, 222, a, "big", "middle")
    for x in (140, 400, 660):
        s.text(x, 246, "= 1／4", "b", "middle")
    s.rect(40, 262, 720, 38, "panel", r=6)
    s.text(400, 287, "有突變和沒突變的細胞長得一樣快，所以這個比例一輩子不變。", "t", "middle")
    bk.fig(s, "一個突變出生時，它的比例就定了", "腫瘤有 4 個細胞時出現的突變，永遠占 1／4 的細胞。腫瘤變大，帶突變的細胞也跟著等比例變多。所以突變的比例，記錄了它出生時腫瘤有多大。",
           "這裡數的是細胞比例。在沒有 CN 變化的雙倍體腫瘤裡，一個細胞有兩份，突變只在其中一份，所以 VAF 是細胞比例的一半（1／4 的細胞 → VAF 1／8）。",
           "原文的例子：腫瘤有 100 個細胞時出現的突變占 1／100；分裂一代後是 200 個細胞裡的 2 個，還是 1／100。細胞數是教學數字。", None, ("E3-17",))

    # 2. Later mutations: smaller share, but many more of them.
    s = S("vafrate-2", 800, 350)
    s.text(40, 40, "腫瘤長到", "s")
    s.text(200, 40, "這一輪新出現的突變（每個新細胞帶 1 個）", "s")
    s.text(620, 40, "每個突變的比例", "s")
    for r, n in enumerate([2, 4, 8, 16]):
        y = 82 + r * 60
        s.text(40, y + 6, f"{n} 個細胞時", "b")
        for k in range(n):
            s.star(212 + k * 23, y, 9)
        s.rect(620, y - 9, 120, 18, "panel2", r=3)
        s.rect(620, y - 9, 120 / n, 18, "c2", r=3)
        s.text(750, y + 6, f"1／{n}", "n")
    s.rect(40, 312, 720, 30, "panel", r=6)
    s.text(400, 333, "越晚出現的突變，比例越小，但數量越多。", "t", "middle")
    bk.fig(s, "越晚出生，比例越小、數量越多", "腫瘤每多長一輪，分裂的細胞就加倍，新突變也加倍。可是這些新突變出生時腫瘤已經比較大，所以每個都只占很小的比例。",
           "紫色長條是比例，不是突變數。真實腫瘤每次分裂多幾個突變不固定，這裡用「每個新細胞 1 個」只是教學數字。",
           None, None, ("E3-17",))

    # 3. Cumulative count vs 1/f is a straight line; its slope is the rate.
    s = S("vafrate-3", 800, 360)
    x0, y0 = 110, 290
    fx = lambda v: x0 + v * 34
    fy = lambda m: y0 - m * 7
    s.arrow(x0, y0, fx(18.5), y0, c="line2", sw=2)
    s.arrow(x0, y0, x0, fy(33.5), c="line2", sw=2)
    s.line(fx(1), fy(0), fx(17), fy(32), "c2", 3)
    pts = [(2, 2), (4, 6), (8, 14), (16, 30)]
    for v, m in pts:
        s.circle(fx(v), fy(m), 7, "mut", "cellline", 1)
        s.text(fx(v), y0 + 20, str(v), "n", "middle")
        s.text(fx(v) - 12, fy(m) - 4, f"{m} 個", "n", "end")
    s.text(fx(9), y0 + 44, "1／f：比例的倒數（比例越小，越往右）", "s", "middle")
    s.lines(x0 - 10, fy(31), ["比例 ≥ f", "的突變", "總數"], "s", "end", 17)
    s.line(fx(8), fy(14), fx(16), fy(14), "ink2", 1.5, True)
    s.line(fx(16), fy(14), fx(16), fy(30), "ink2", 1.5, True)
    s.text(fx(12), fy(14) + 18, "右移 8", "s", "middle")
    s.text(fx(16) + 10, fy(22), "上升 16", "s")
    s.rect(140, 30, 300, 68, "panel", r=6)
    s.text(290, 56, "斜率 = 16 ÷ 8 = 2", "b", "middle")
    s.text(290, 82, "= 每次分裂多出的突變數", "s", "middle")
    bk.fig(s, "把突變數畫成 1／f 的函數：中性時是一條直線", "用上一張圖的數字：比例 ≥ 1／2 的有 2 個，≥ 1／4 的有 6 個，≥ 1／8 的有 14 個，≥ 1／16 的有 30 個。把橫軸換成比例的倒數，四個點正好在一條直線上。直線的斜率就是突變速度。",
           "直線是「沒有天擇」時的預測。看到直線，不等於證明沒有天擇（見本章後面的批評）。",
           "原文的式子：M(f) = (μ／β)(1／f − 1／f_max)。M(f) 是比例 ≥ f 的突變數，μ 是每次分裂的突變率，β 見下兩張圖。作者稱這是 1／f 冪次律。", None, ("E3-17",))

    # 4. Real data: cut a window out of the VAF histogram.
    s = S("vafrate-4", 800, 420)
    x0, y0, W = 80, 270, 640
    fv = lambda v: x0 + v / .6 * W
    s.rect(fv(.12), 40, fv(.24) - fv(.12), y0 - 40, "hl", r=0)
    s.rect(x0, 40, fv(.1) - x0, y0 - 40, "panel", r=0)
    for i in range(3, 60):
        v = i / 100
        cl = 150 * math.exp(-.5 * ((v - .5) / .03) ** 2)
        tail = (3.2 / v if v < .3 else 0)
        for val, c in [(tail, "c2"), (cl, "mut")]:
            if val > 1.5:
                h = min(val, 160)
                s.rect(fv(v) - 4.7, y0 - h, 9.4, h, c if v >= .1 else "panel3", r=1)
    s.line(x0, y0, x0 + W + 10, y0, "ink2", 2)
    for v in (.12, .24, .5):
        s.text(fv(v), y0 + 20, f"{v:g}", "s", "middle")
    s.text(x0 + W / 2, y0 + 44, "VAF", "t", "middle")
    s.lines(fv(.05), 60, ["太低，", "測不準"], "s", "middle", 17)
    s.lines(fv(.18), 60, ["只用這一段", "0.12–0.24"], "b", "middle", 18)
    s.lines(fv(.5), 92, ["> 0.25", "當作 clonal，不用"], "s", "middle", 17)
    chips = ["purity ≥ 70%", "深度 ≥ 10、≥ 3 條 read", "窗內 ≥ 12 個突變", "R² ≥ 0.98 才算直線"]
    for i, c in enumerate(chips):
        x = 40 + i * 182
        s.rect(x, 352, 172, 44, "panel", r=8)
        s.text(x + 86, 380, c, "s", "middle")
    s.text(400, 336, "還要先挑樣本：", "s", "middle")
    bk.fig(s, "真實資料：只剪一段窗來畫", "真實的 VAF 直方圖兩端都不能用：右邊是 clonal 突變，比例和出生時間無關；左邊太低，定序測不準。作者只取 VAF 0.12 到 0.24 這段，畫成上一張的直線圖。",
           "窗的位置是作者為了 purity 和偵測極限選的固定值，不是每個腫瘤各自算出來的。",
           "原文：所有樣本都用 [0.12–0.24]；purity 都 ≥ 70%；突變要深度 ≥ 10 且至少 3 條 read 支持；窗內至少 12 個突變；R² ≥ 0.98 才判為中性。另外只用沒有 CN 變化的區域重做一次，結果相近。都是 short read 資料。", None, ("E3-17",))

    # 5. The slope is mu / beta: lineages that die hide the true rate.
    s = S("vafrate-5", 800, 360)
    def tree(cx, dead):
        lv = [[cx], [cx - 80, cx + 80], [cx - 120, cx - 40, cx + 40, cx + 120]]
        ys = [70, 150, 230]
        for d in (1, 2):
            for i, x in enumerate(lv[d]):
                s.line(lv[d - 1][i // 2], ys[d - 1] + 18, x, ys[d] - 18, "line2", 2, i in dead and d == 2)
        for d in range(3):
            for i, x in enumerate(lv[d]):
                gone = d == 2 and i in dead
                s.cell(x, ys[d], 18, "normal" if gone else "c1", (), dash=gone, op=.5 if gone else None)
                if gone:
                    s.xmark(x, ys[d], 8)
    tree(200, set())
    tree(600, {1, 2})
    s.line(400, 40, 400, 300, "line", 1.5, True)
    s.text(200, 30, "每次分裂，兩個都活下來", "h", "middle")
    s.text(600, 30, "有些分裂白做：一個死掉", "h", "middle")
    s.text(200, 282, "β = 1、每次分裂 2 個突變", "b", "middle")
    s.text(600, 282, "β = 0.5、每次分裂 1 個突變", "b", "middle")
    s.rect(40, 304, 720, 44, "panel", r=8)
    s.text(400, 332, "兩邊畫出來的直線，斜率都是 2", "t", "middle")
    bk.fig(s, "斜率不是真的突變率：被 β 打了折", "資料只給斜率 μ／β。β 是「兩個後代都活下來」的分裂比例。細胞死得多，要分裂更多次才長到一樣大，突變也就更多。所以同一條直線，可以是突變多、細胞很少死，也可以是突變少、細胞死很多。",
           "所以這個方法量到的是「有效」突變率。β 在人類腫瘤裡量不到，真正每次分裂的突變率也就不知道。",
           "原文：若只有 1／100 的分裂留下兩個活的後代（β = 0.01），真正的突變率 μ 比報告的有效突變率低 100 倍。", None, ("E3-17",))

    # 6. What they measured.
    s = S("vafrate-6", 800, 430)
    s.text(40, 30, "符合直線（R² ≥ 0.98）的腫瘤比例", "h")
    rows = [("全部 14 種癌", 323, 904), ("大腸癌 CIN", 31, 82), ("大腸癌 MSI", 3, 19), ("胃癌（全基因組）", 60, 78)]
    for r, (name, k, n) in enumerate(rows):
        y = 70 + r * 48
        s.text(40, y + 6, name, "b")
        s.rect(230, y - 11, 420, 22, "panel2", r=3)
        s.rect(230, y - 11, 420 * k / n, 22, "c1", r=3)
        s.text(662, y + 6, f"{k}／{n}", "n")
    s.text(40, 284, "在符合直線的腫瘤裡，量到的有效突變率", "h")
    for i, (name, a, b, la, lb) in enumerate([("大腸癌", 1, 15, "CIN", "MSI"), ("突變類型", 1, 10, "其他類型", "C>T")]):
        x = 40 + i * 380
        s.text(x, 318, name, "b")
        s.rect(x + 90, 334, 16 * a, 18, "panel3", r=2); s.text(x + 90 + 16 * a + 8, 348, la, "s")
        s.rect(x + 90, 366, 16 * b, 18, "c2", r=2); s.text(x + 90 + 16 * b + 8, 380, lb, "s")
    s.text(40, 414, "長條長度：MSI 約是 CIN 的 15 倍以上；C>T 約是其他類型的 10 倍（原文寫「超過」和「接近」）。", "s")
    bk.fig(s, "他們量到什麼", "Williams 2016 用這個方法看了 904 個腫瘤，323 個符合直線，作者判為中性演化。在這些腫瘤裡，MSI 大腸癌的有效突變率是 CIN 的 15 倍以上；C>T 突變的速度接近其他類型的 10 倍。",
           "「不符合直線」的腫瘤，這個方法完全估不出速率。所以這些速率只代表約三分之一的腫瘤。",
           "原文：323／904，14 種癌；大腸癌 CIN 31／82、MSI 3／19；胃癌全基因組 60／78。作者用模擬檢查：95% 的模擬能把突變率估到 15% 以內。資料都是 short read，purity 都 ≥ 70%。", "還在爭論", ("E3-17",))

    # 7. Critique 1: WGD drops a clonal peak into the window.
    s = S("vafrate-7", 800, 330)
    def hist(cx, peaks, title):
        x0, y0, W = cx - 170, 230, 340
        fv = lambda v: x0 + v / .6 * W
        s.text(cx, 30, title, "h", "middle")
        s.rect(fv(.12), 50, fv(.24) - fv(.12), y0 - 50, "hl", r=0)
        for i in range(10, 60):
            v = i / 100
            tail = 2.4 / v if v < .3 else 0
            h = tail
            hot = 0
            for p in peaks:
                hot = max(hot, 120 * math.exp(-.5 * ((v - p) / .025) ** 2))
            for val, c in [(tail, "c2"), (hot, "mut")]:
                if val > 1.5:
                    hh = min(val, 150)
                    s.rect(fv(v) - 2.6, y0 - hh, 5.2, hh, c, r=1)
        s.line(x0, y0, x0 + W, y0, "ink2", 2)
        for v in (.12, .24, .5):
            s.text(fv(v), y0 + 18, f"{v:g}", "s", "middle")
    hist(200, [.5], "一般雙倍體腫瘤")
    hist(600, [.5, .25], "整套加倍（WGD）後的腫瘤")
    s.line(400, 40, 400, 260, "line", 1.5, True)
    s.lines(470, 70, ["加倍後才出現的", "clonal 突變：1／4"], "s", "middle", 17)
    s.arrow(542, 82, 560, 102, c="ink2", sw=1.5, head=6)
    s.rect(40, 276, 720, 44, "panel", r=8)
    s.text(400, 304, "窗裡混進一個 clonal 峰，直線就被破壞", "t", "middle")
    bk.fig(s, "批評一：窗裡可能混進 clonal 突變", "整套染色體加倍以後，每個位置有 4 份。加倍後才出現的 clonal 突變只在其中 1 份，VAF 在 0.25 左右，正好掉進 0.12–0.24 這段窗。這時偏離直線，不是因為天擇。",
           "反過來也會錯：VAF 換算成細胞比例，本來就需要 purity、ploidy 和局部 CN。只看 VAF 的窗，等於假設這些都已經對了。",
           "Tarabichi 2018：Williams 分析的資料裡，37% 的腫瘤有 WGD；加倍後的 clonal 峰「在 VAF 0.25 或更低」。", "還在爭論", ("E3-20",))

    # 8. Critique 2: a straight line does not prove neutrality.
    s = S("vafrate-8", 800, 400)
    s.text(200, 28, "沒有天擇的腫瘤", "h", "middle")
    s.text(600, 28, "有一群長得特別快的腫瘤", "h", "middle")
    s.cluster(200, 110, 90, 58, lambda dx, dy: "c1", r=7)
    s.cluster(600, 110, 90, 58, lambda dx, dy: "c2" if dx > .05 else "c1", r=7)
    for cx in (200, 600):
        s.arrow(cx, 178, cx, 206, sw=2)
        bx, by = cx - 80, 300
        s.line(bx, by, bx + 160, by, "line2", 2); s.line(bx, by, bx, by - 84, "line2", 2)
        s.line(bx + 10, by - 6, bx + 150, by - 78, "c2", 3)
        for k in range(5):
            t = k / 4
            s.circle(bx + 20 + t * 120, by - 11 - t * 62 + (3 if k % 2 else -3), 4, "mut")
        s.text(cx, by + 20, "都是直線（R² ≥ 0.98）", "s", "middle")
    s.line(400, 40, 400, 330, "line", 1.5, True)
    for i, (big, l1, l2) in enumerate([("約 11%", "有一群受天擇時，", "才被判成非中性"), ("53.5%", "非中性腫瘤", "被誤判成中性"), ("0.42", "分辨能力 AUC", "（0.5 = 擲硬幣）")]):
        x = 40 + i * 245
        s.rect(x, 342, 230, 50, "panel", r=8)
        s.text(x + 14, 375, big, "big")
        s.text(x + 104, 364, l1, "s")
        s.text(x + 104, 382, l2, "s")
    bk.fig(s, "批評二：直線不代表沒有天擇", "Tarabichi 2018 在模擬裡放進一群受天擇的細胞，結果多數還是畫出直線。改用更接近真實的隨機分裂模擬，分辨能力比擲硬幣還差。所以「是直線」最多只能說「沒看到天擇」，不能說「證明沒有天擇」。",
           "沒有拒絕虛無假說，不等於虛無假說是對的。單一樣本的隨機雜訊，就可能讓中性腫瘤偏離直線，或讓非中性腫瘤看起來像直線。",
           "Tarabichi 2018：一群受天擇的模擬，只有約 11% 被判成非中性；1,919 個中性加 1,919 個非中性的分支過程模擬，非中性被判成中性 53.5%，AUC 0.42。另外用 dN／dS 檢查，被判為「中性」的腫瘤，其 subclonal 突變裡仍有顯著的正向天擇。", "還在爭論", ("E3-20",))

    # 9. Summary: what one bulk sample gives.
    s = S("vafrate-9", 800, 330)
    boxes = [(30, "一塊 bulk 樣本", "VAF 清單"), (220, "剪窗", "0.12–0.24、CN 正常"), (410, "畫 M(f) 對 1／f", "是不是直線？")]
    for x, a, b in boxes:
        s.rect(x, 60, 160, 76, "panel", r=8)
        s.text(x + 80, 92, a, "b", "middle")
        s.text(x + 80, 116, b, "s", "middle")
    s.arrow(194, 98, 216, 98, sw=2.5); s.arrow(384, 98, 406, 98, sw=2.5)
    s.arrow(574, 86, 610, 60, sw=2.5); s.arrow(574, 112, 610, 150, sw=2.5)
    s.rect(614, 30, 170, 60, "c1", r=8, op=.25)
    s.text(699, 56, "是：斜率 = μ／β", "b", "middle"); s.text(699, 78, "有效突變率", "s", "middle")
    s.rect(614, 128, 170, 60, "panel2", r=8)
    s.text(699, 154, "不是：估不出", "b", "middle"); s.text(699, 176, "（約三分之二）", "s", "middle")
    s.text(400, 230, "這一步靠的假設", "h", "middle")
    for i, a in enumerate(["沒有天擇", "細胞同步分裂", "速率固定", "purity、CN 已知"]):
        x = 40 + i * 182
        s.rect(x, 250, 172, 40, "panel", r=20)
        s.text(x + 86, 275, a, "s", "middle")
    s.text(400, 318, "Tarabichi 2018 指出這些假設常不成立；不成立時，斜率不能當速率。", "s", "middle")
    bk.fig(s, "整理：一塊 bulk 樣本能給什麼", "VAF 方法是少數只用一塊 bulk 樣本就能談突變速度的方法。它給的是被 β 打折的有效突變率，而且只在「看起來中性」的腫瘤上才算得出來。",
           "這個方法只看 VAF，不看突變落在哪條 HP。它也沒有用過 long read 資料。",
           "Williams 2016 和 Tarabichi 2018 的資料都是 short read。Tarabichi 提到同一團隊後來改用貝氏方法估天擇係數，那篇本站沒有讀。", "還在爭論", ("E3-17", "E3-20"))
