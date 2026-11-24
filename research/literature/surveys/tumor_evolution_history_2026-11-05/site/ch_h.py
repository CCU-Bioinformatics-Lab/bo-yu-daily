"""Chapter: timing gains with CN multiplicity (Gerstung 2020, Mitchell 2018, GRITIC 2024).

Added 2026-11-10. Numbers are checked against the cached full texts; quotes and locations are in
../../mutation_rate_detection_2026-11-10/multiplicity_verification.md. Star counts (5, 15, 20) and the
age mapping in figure 6 are teaching numbers. No simulator decisions here.
"""
from lib import S


def bars3(s, x, y, w, stars_dad, stars_copy, stars_mom, gap=30):
    """dad, dad copy, mom; each stars list holds (position 0..1, color)."""
    for k, (c, st) in enumerate([("dad", stars_dad), ("dad", stars_copy), ("mom", stars_mom)]):
        by = y + k * gap
        s.bar(x, by, w, c, 14)
        for p, col in st:
            s.star(x + 10 + p * (w - 20), by, 8, col)


def build(bk):
    bk.chapter("mtime", "從 multiplicity 定時間",
               "上一章用 VAF 的形狀量速度。這一章換一個線索：突變在幾份 DNA 上。圖 {events:1} 的影印機比喻說過，影印前的錯字會跟著被複製。這一章把它變成一把尺，量 gain 是什麼時候發生的，最後看怎麼換成年份。")

    # 1. Read multiplicity from VAF in a 2+1 region.
    s = S("mtime-1", 800, 330)
    s.text(200, 28, "一段有 3 份的區域（2+1）", "h", "middle")
    bars3(s, 50, 90, 300, [(.15, "mut"), (.45, "mut"), (.8, "star2")], [(.15, "mut"), (.45, "mut")], [(.3, "star2"), (.65, "star2")])
    s.text(40, 95, "", "s")
    for k, t in enumerate(["爸爸", "爸爸（多一份）", "媽媽"]):
        s.text(360, 95 + k * 30, t, "s")
    s.rect(40, 200, 330, 80, "panel", r=8)
    s.star(62, 226, 8); s.text(78, 231, "在 2 份上（multiplicity 2）", "s")
    s.star(62, 256, 8, "star2"); s.text(78, 261, "只在 1 份上（multiplicity 1）", "s")
    x0, y0, W = 470, 250, 300
    fv = lambda v: x0 + v * W
    s.line(x0, y0, x0 + W, y0, "ink2", 2)
    s.rect(fv(1 / 3) - 22, y0 - 150, 44, 150, "star2", r=2)
    s.rect(fv(2 / 3) - 22, y0 - 75, 44, 75, "mut", r=2)
    s.text(fv(1 / 3), y0 + 20, "1／3", "n", "middle"); s.text(fv(2 / 3), y0 + 20, "2／3", "n", "middle")
    s.text(x0 + W / 2, y0 + 44, "VAF（purity 100%）", "s", "middle")
    s.text(620, 28, "定序後：兩個峰", "h", "middle")
    s.text(fv(1 / 3), y0 - 160, "1 份", "s", "middle"); s.text(fv(2 / 3), y0 - 85, "2 份", "s", "middle")
    bk.fig(s, "數一數：每個突變在幾份上", "一段 DNA 有 3 份時，在 1 份上的突變 VAF 約 1／3，在 2 份上的約 2／3。所以從 VAF 就能讀出每個突變的 multiplicity。",
           "purity 不是 100% 時，兩個峰會一起往左移。要先估好 purity 和這段的 CN，才能把 VAF 換成 multiplicity。",
           None, "確定", ("E7-01",))

    # 2. Turn the counts into a time.
    s = S("mtime-2", 800, 420)
    s.text(150, 28, "gain 前（時間 0 → 0.5）", "h", "middle")
    s.bar(30, 90, 240, "dad", 14); s.bar(30, 130, 240, "mom", 14)
    for k in range(5):
        s.star(52 + k * 46, 90, 8); s.star(52 + k * 46, 130, 8)
    s.text(150, 170, "每份各多 5 個", "s", "middle")
    s.arrow(285, 110, 335, 110, "gain", sw=2.5)
    s.text(565, 28, "gain 後（時間 0.5 → 1）", "h", "middle")
    bars3(s, 350, 80, 330, [(k / 4 * .45, "mut") for k in range(5)] + [(.55 + k / 4 * .4, "star2") for k in range(5)],
          [(k / 4 * .45, "mut") for k in range(5)] + [(.55 + k / 4 * .4, "star2") for k in range(5)],
          [(k / 4 * .45, "mut") for k in range(5)] + [(.55 + k / 4 * .4, "star2") for k in range(5)], gap=34)
    s.text(565, 200, "3 份各再多 5 個（藍星）", "s", "middle")
    s.text(700, 85, "爸爸", "s"); s.text(700, 119, "爸爸（多一份）", "s"); s.text(700, 153, "媽媽", "s")
    s.rect(40, 226, 340, 112, "panel", r=8)
    s.text(60, 254, "在 2 份上：n₂ = 5", "b")
    s.text(60, 282, "在 1 份上：n₁ = 5 + 15 = 20", "b")
    s.text(60, 310, "（媽媽那 5 個紅星也只在 1 份上）", "s")
    s.rect(420, 226, 340, 112, "c1", r=8, op=.22)
    s.text(590, 258, "T = 3 × n₂ ÷ (2 × n₂ + n₁)", "b", "middle")
    s.text(590, 290, "= 15 ÷ 30 = 0.5", "big", "middle")
    s.text(590, 320, "正好是 gain 發生的時間", "s", "middle")
    s.text(400, 370, "紅星：gain 前出現　藍星：gain 後出現", "s", "middle")
    s.text(400, 400, "星星數是教學數字；式子是 Gerstung 2020 給 2+1 區域的公式", "s", "middle")
    bk.fig(s, "把數量變成時間", "gain 越晚，gain 前累積的突變越多，在 2 份上的突變也越多。所以「2 份上的突變」和「1 份上的突變」的比例，就是一把尺。這把尺量出的時間叫 molecular time。",
           "最容易漏掉的是：gain 前落在另一條（媽媽那條）的突變，也只在 1 份上。所以 n₁ 混了 gain 前和 gain 後的突變，式子要乘 3 才對得上。",
           "原文的三種公式：2+1 是 T = 3n₂／(2n₂ + n₁)；2+2 和 2+0 是 T = 2n₂／(2n₂ + n₁)。這個原理在細胞株實驗裡驗證過：WGD 前的突變 90.19% 判斷正確。", "確定", ("E7-01", "E7-03"))

    # 3. Early gain vs late gain.
    s = S("mtime-3", 800, 320)
    for cx, T, title in [(200, .1, "很早就 gain（T = 0.1）"), (600, .9, "很晚才 gain（T = 0.9）")]:
        n2 = round(10 * T)
        n1 = n2 + round(30 * (1 - T))
        s.text(cx, 28, title, "h", "middle")
        x0, y0, W = cx - 150, 230, 300
        s.line(x0, y0, x0 + W, y0, "ink2", 2)
        for v, n, c in [(1 / 3, n1, "star2"), (2 / 3, n2, "mut")]:
            h = n * 5.5
            s.rect(x0 + v * W - 24, y0 - h, 48, h, c, r=2)
            s.text(x0 + v * W, y0 - h - 10, f"{n} 個", "n", "middle")
            s.text(x0 + v * W, y0 + 20, "1 份" if v < .5 else "2 份", "s", "middle")
    s.line(400, 40, 400, 270, "line", 1.5, True)
    s.rect(40, 270, 720, 40, "panel", r=8)
    s.text(400, 296, "2 份上的突變越多，gain 越晚", "t", "middle")
    bk.fig(s, "早 gain 和晚 gain，長得不一樣", "gain 發生得很早，那時還沒什麼突變可以被複製，所以幾乎沒有 2 份上的突變。gain 發生得很晚，很多突變已經在了，2 份上的突變就很多。",
           "這裡假設突變速度一直固定。速度變了，T 就不再等於真實時間的比例。",
           "原文：如果 gain 在受精後不久發生，幾乎沒有一起被複製的突變；如果在 clonal 演化的尾聲，就有很多。數字用上一張圖的教學設定（每段時間每份累積的突變數相同）。", "確定", ("E7-01",))

    # 4. Four timing labels and how mutations split.
    s = S("mtime-4", 800, 400)
    labels = [("c1", "early clonal", "每個細胞都有，在 2 份以上"), ("c2", "late clonal", "每個細胞都有，只在 1 份，而且另一條已經不在"),
              ("panel3", "unspecified clonal", "每個細胞都有，但分不出前後"), ("c3", "subclonal", "只有部分細胞有")]
    for i, (c, a, b) in enumerate(labels):
        y = 40 + i * 36
        s.rect(40, y - 12, 22, 22, c, r=4)
        s.text(74, y + 4, a, "b")
        s.text(240, y + 4, b, "s")
    for r, (name, vals) in enumerate([("全部點突變（4,700 萬個）", [22, 7, 53, 17]), ("driver 點突變（5,913 個）", [29, 5, 56, 8])]):
        y = 218 + r * 82
        s.text(40, y - 16, name, "b")
        x = 40
        for (c, *_), v in zip(labels, vals):
            w = 7 * v
            s.rect(x, y, w, 30, c, r=0)
            if v >= 7:
                s.text(x + w / 2, y + 20, f"{v}%", "n", "middle", "on" if c != "panel3" else None)
            else:
                s.text(x + w / 2, y + 48, f"{v}%", "n", "middle")
            x += w
    s.text(40, 388, "PCAWG 2,583 個樣本；百分比是原文的四捨五入值", "s")
    bk.fig(s, "四種時間標籤", "每個突變依「幾個細胞有」和「在幾份上」分成四類。真實資料裡，一半以上的 clonal 突變落在沒有 gain 的區域，所以分不出前後。Driver 比一般突變更常是 early clonal。",
           "late clonal 不是「只在 1 份上」就算。像圖 2 裡媽媽那條的紅星，只在 1 份上卻是 gain 前出現的。原文只在另一條已經不在（minor CN 為 0）時，才把 1 份上的突變叫 late clonal。",
           "Gerstung 2020（PCAWG）：全部點突變 22% early clonal、7% late clonal、53% unspecified clonal、17% subclonal；driver 是 29%、5%、56%、8%。TP53 和 KRAS 的 driver 在 early clonal 分別富集 12 倍和 8 倍。都是 short read 資料。", "確定", ("E7-01",))

    # 5. Molecular time is relative.
    s = S("mtime-5", 800, 290)
    x0, x1, y = 80, 720, 110
    fx = lambda t: x0 + t * (x1 - x0)
    s.line(x0, y, x1, y, "ink2", 3)
    for t in (0, .5, 1):
        s.line(fx(t), y - 8, fx(t), y + 8, "ink2", 2)
        s.text(fx(t), y + 28, f"{t:g}", "n", "middle")
    s.lines(fx(0), y + 50, ["受精卵"], "s", "middle")
    s.lines(fx(1), y + 50, ["clonal 突變", "全部累積完"], "s", "middle", 17)
    s.rect(fx(.10), y - 54, fx(.87) - fx(.10), 30, "c1", r=4, op=.35)
    s.line(fx(.60), y - 58, fx(.60), y - 20, "c1", 4)
    s.text(fx(.60), y - 66, "所有 gain 的中位數 0.60", "s", "middle")
    s.text(fx(.10) + 6, y - 34, "中間一半：0.10–0.87", "s")
    s.rect(fx(0), y + 82, fx(.1) - fx(0), 24, "c2", r=4)
    s.text(fx(.1) + 10, y + 100, "膠質母細胞瘤：7、19、20 號的 gain 多在前 10%", "s")
    s.rect(fx(.8), y + 122, fx(1) - fx(.8), 24, "c3", r=4, dash=True, op=.6)
    s.text(fx(.8) - 10, y + 140, "肺癌、黑色素瘤、乳突狀腎癌：多在後段", "s", "end")
    bk.fig(s, "Molecular time 是相對的", "molecular time 從 0 到 1，看的是「這件事之前，已經累積了多少比例的 clonal 突變」。它不是年份。在 PCAWG 裡，gain 從很早到很晚都有；同一種癌症的不同染色體，時間分布常常很像。",
           "後段那條是虛線，因為原文只寫「接近 molecular time 的尾端」，沒有給數字範圍。",
           "Gerstung 2020：gain 的 molecular time 中位 0.60，IQR 0.10–0.87。near-diploid 腫瘤中 57%（468／815）的 gain 集中在相近的時間點，比隨機多 61%。WGD 的腫瘤，所有 gain 聚在同一個時間點。", "確定", ("E7-01",))

    # 6. To years: assume how fast the clock runs.
    s = S("mtime-6", 800, 380)
    x0, x1 = 80, 720
    age = lambda a: x0 + a / 60 * (x1 - x0)
    s.text(400, 28, "同一個 molecular time（0.5），三種時鐘假設", "h", "middle")
    for r, (name, at) in enumerate([("時鐘一直固定", 30), ("最後 15 年加快 5 倍", 48), ("最後 15 年加快 20 倍", 51.4)]):
        y = 80 + r * 64
        s.text(40, y - 14, name, "b")
        s.line(x0, y + 10, x1, y + 10, "line2", 2)
        if r:
            s.rect(age(45), y + 2, age(60) - age(45), 16, "hl", r=2)
        s.star(age(at), y + 10, 11)
        s.text(age(at), y + 38, f"約 {at:g} 歲", "s", "middle")
    for a in (0, 30, 45, 60):
        s.text(age(a), 300, f"{a}", "n", "middle")
    s.text(age(60), 318, "診斷", "s", "middle"); s.text(age(0), 318, "出生", "s", "middle")
    s.rect(40, 334, 720, 38, "panel", r=8)
    s.text(400, 359, "假設越晚加速，推算出的時間越靠近診斷", "t", "middle")
    bk.fig(s, "換成年份：要先假設時鐘多快", "molecular time 要換成年齡，得知道突變累積的速度。作者用 CpG>TpG 突變當時鐘，但癌症裡這個時鐘可能加快。假設加快越多，推算出的事件時間就越靠近診斷。",
           "圖中的年齡是本站用簡化模型算的教學數字（60 歲診斷、最後 15 年加速），不是原文結果。原文的換算還有其他細節。",
           "Gerstung 2020：CpG>TpG 在癌症中約快 1–10 倍；一般癌別選 5 倍，腦癌 2.5 倍，卵巢癌 7.5 倍，加速區間設在診斷前 15 年。即使假設加快 20 倍，WGD 在部分癌別仍在診斷前好幾年，甚至十年以上；卵巢腺癌的中位潛伏期超過 10 年。", "還在爭論", ("E7-01",))

    # 7. Real example: kidney cancer 3p loss + 5q gain.
    s = S("mtime-7", 800, 280)
    x0, x1 = 80, 720
    age = lambda a: x0 + a / 65 * (x1 - x0)
    y = 100
    s.line(x0, y, x1, y, "ink2", 3)
    s.rect(age(8), y - 16, age(19) - age(8), 32, "c2", r=6, op=.35)
    s.star(age(13), y, 12)
    s.lines(age(13), y - 50, ["t(3;5)：3p 丟一份、", "5q 多一份（同一次事件）"], "s", "middle", 17)
    s.text(age(13), y + 38, "兒童或青少年", "b", "middle")
    s.line(age(19), y + 60, age(60), y + 60, "mut", 2, True)
    s.text((age(19) + age(60)) / 2, y + 84, "到診斷：約 30–50 年", "b", "middle")
    s.circle(age(60), y, 12, "c3", "cellline")
    s.text(age(60), y + 38, "診斷", "b", "middle")
    s.text(age(0), y + 30, "出生", "s", "middle")
    s.rect(40, 216, 720, 50, "panel", r=8)
    s.text(400, 246, "靠的是：5q 上 2 份和 1 份的突變比例，加上「每年約 87 個突變」的固定速率", "s", "middle")
    bk.fig(s, "真實例子：腎癌的第一步在青少年", "Mitchell 2018 研究透明細胞腎癌（ccRCC）。5q 多一份時，上面的突變分成 2 份和 1 份兩群，比例給出 gain 的相對時間。再用固定速率換成年齡，多數病人的 t(3;5) 落在兒童或青少年，比診斷早 30–50 年。",
           "這個結論靠「突變速率一生固定」。作者用三個觀察支持它：突變數和年齡成直線，同一腫瘤的不同 subclone 突變數相近，突變主要來自兩種 clock-like 過程。換到別的癌症不一定成立。",
           "Mitchell 2018：每年 87 個突變（95% CI 80–94），病人間標準差每年 17 個；33 位病人 34 個腫瘤，short read。t(3;5) 和 MRCA 之間還隔了數年到數十年。", "確定", ("E7-06",))

    # 8. What this ruler cannot see.
    s = S("mtime-8", 800, 340)
    panels = [("沒有 gain 的區域", "分不出前後", "53% 的點突變"), ("gain 很多次的區域", "可能的歷史很多條", "WGD 腫瘤 29.8%"),
              ("時鐘速度改變", "年份跟著偏", "要另外假設"), ("後來又丟掉一份", "之前的 gain 看不到", "loss 無法定量定時")]
    for i, (a, b, c) in enumerate(panels):
        x = 30 + i * 190
        s.rect(x, 40, 176, 250, "panel", r=10)
        s.text(x + 88, 70, a, "b", "middle")
        cx, cy = x + 88, 150
        if i == 0:
            s.bar(cx - 60, cy - 15, 120, "dad"); s.bar(cx - 60, cy + 15, 120, "mom")
            s.star(cx - 20, cy - 15, 8); s.star(cx + 25, cy + 15, 8)
            s.text(cx, cy + 58, "?", "big", "middle")
        elif i == 1:
            for k in range(4):
                s.bar(cx - 60, cy - 36 + k * 22, 120, "dad" if k < 3 else "mom", 12)
            s.text(cx, cy + 66, "?", "big", "middle")
        elif i == 2:
            s.line(cx - 60, cy + 30, cx - 10, cy + 20, "c2", 3); s.line(cx - 10, cy + 20, cx + 60, cy - 40, "c2", 3)
            s.text(cx - 60, cy + 50, "時間 →", "s")
        else:
            s.bar(cx - 60, cy - 15, 120, "dad"); s.bar(cx - 60, cy + 15, 120, "mom", dash=True)
            s.xmark(cx, cy + 15, 9)
        s.text(x + 88, 238, b, "s", "middle")
        s.text(x + 88, 266, c, "n", "middle")
    s.text(400, 322, "這把尺只量「有 gain 的區域」，量出來的是相對時間", "t", "middle")
    bk.fig(s, "這把尺量不到什麼", "multiplicity 只在有 gain 的區域有用，而且需要一段裡有夠多的突變。gain 疊了好幾次時，可能的歷史有很多條。換成年份還要假設時鐘的速度。",
           "所以單一 bulk 樣本給的是事件的先後和相對時間。年份是模型推估，不是量測。",
           "Gerstung 2020：53% 的點突變是 unspecified clonal。GRITIC（Baker 2024，6,091 個腫瘤）：WGD 腫瘤的 gain 區有 29.8% 的後驗機率落在「比最簡單路徑多事件」的歷史；作者也說 clonal loss 無法定量定時，loss 可能讓先前的 gain 看不到。都是 short read 資料。", "還在爭論", ("E7-01", "E7-09"))
