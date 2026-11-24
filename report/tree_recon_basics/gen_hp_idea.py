"""Page 8 (hp-idea; swapped before why-sim 2026-11-22): the hypothesis we want to test: does adding HP information help reconstruction?

Bridge page 7b (sketch approved 2026-11-22). User: only state the hypothesis, no results on this page.
Read example is page 1's SNV1 (depth 15, ref 9, alt 6, SNV on HP1, purity 0.8 -> 2 normal cells): split here as
HP1 ref 2 / alt 6, HP2 ref 7 / alt 0 (sums 9 / 6). 示意.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 476
s = S("hp-idea", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


# ① long read carries HP ---------------------------------------------------------------------------------
PW = 560
s.rect(0, 0, PW, 300, "panel", r=12)
badge(26, 30, 1)
s.text(50, 38, "long read 多了 HP 資訊", "h")
tag(s, PW - 90, 34, "示意", "demo")
cx, cy = 110, 150
s.circle(cx, cy, 58, "on", "cellline", 2)
s.bar(cx - 40, cy - 16, 80, "hp1", 14)
s.bar(cx - 40, cy + 12, 80, "hp2", 14)
s.star(cx, cy - 9, 10)
s.text(cx, cy + 92, "腫瘤細胞", "s", "middle", "ink2")
rx = 210
for j in range(8):  # HP1: 6 alt (tumour cells) + 2 ref (normal cells), same counts as panel 2
    y = 70 + j * 13
    s.bar(rx + (j % 2) * 20, y, 150, "hp1", 8)
    if j < 6:
        s.star(rx + 75 + (j % 2) * 20, y + 4, 6)
for j in range(7):
    y = 180 + j * 13
    s.bar(rx + (j % 2) * 20, y, 150, "hp2", 8)
s.text(rx + 190, 112, "HP1 的 8 條 read", "s", "start", "hp1")
s.text(rx + 190, 136, "6 條帶 SNV", "s", "start", "mut")
s.text(rx + 190, 228, "HP2 的 7 條 read", "s", "start", "hp2")
s.text(24, 284, "每條 read 標 HP1 或 HP2；SNV 只在 HP1 上", "s", "start", "ink")

# ② two kinds of input -----------------------------------------------------------------------------------
X2 = PW + 20
s.rect(X2, 0, W - X2, 300, "panel", r=12)
badge(X2 + 26, 30, 2)
s.text(X2 + 50, 38, "同一個 SNV，兩種輸入", "h")
tag(s, W - 90, 34, "示意", "demo")
bx, bw = X2 + 24, 270
s.rect(bx, 70, bw, 200, "on", "cellline", r=10, sw=2)
s.text(bx + bw / 2, 104, "只用總計數", "b", "middle", "ink")
s.text(bx + bw / 2, 160, "ref 9、alt 6", "big", "middle", "ink")
s.text(bx + bw / 2, 206, "VAF 6／15 = 0.4", "t", "middle", "ink2")
hx = bx + bw + 24
s.rect(hx, 70, bw, 200, "on", "hp1", r=10, sw=2.5)
s.text(hx + bw / 2, 104, "加上 HP", "b", "middle", "hp1")
s.text(hx + 22, 156, "HP1：ref 2、alt 6", "t", "start", "hp1")
s.text(hx + 22, 196, "HP2：ref 7、alt 0", "t", "start", "hp2")
s.text(hx + 22, 230, "HP1 的 alt 比例：6／8 = 0.75", "s", "start", "ink")
s.text(hx + 22, 256, "ref 2：來自 2 顆正常細胞", "s", "start", "ink2")

# ③ hypothesis -------------------------------------------------------------------------------------------
Y3 = 316
s.rect(0, Y3, W, 160, "panel", r=12)
badge(26, Y3 + 30, 3)
s.text(50, Y3 + 38, "假說：加上 HP，能不能減輕第 8 頁的三個困難？", "h")
tag(s, 1110, Y3 + 34, "假說", "infer")
items = ["CCF 估不準", "相近的 clone 被併掉", "樹形分不出"]
for i, txt in enumerate(items):
    x = 40 + i * 390
    s.text(x, Y3 + 104, txt, "t", "start", "ink")
    s.arrow(x + 210, Y3 + 98, x + 262, Y3 + 98, c="ink2", sw=3)
    s.text(x + 276, Y3 + 108, "?", "big", "start", "mut")
s.text(40, Y3 + 140, "可能的理由：只看 SNV 所在的那條 HP，不被另一條沒有 SNV 的 HP 稀釋。目前只是假說，要用資料測試", "s", "start", "ink2")


TITLE = "加上 HP 資訊，重建會不會更準"  # user edited on the live page 2026-11-22
NOTES = ("這頁說明我們想測的是什麼。左上：long read 的每條 read 都可以標成 HP1 或 HP2，也就是來自哪一條同源染色體；"
         "一個 SNV 只發生在其中一條，例如這裡在 HP1，所以只有 HP1 的 read 帶著它。"
         "右上用第一頁的例子：只看總計數，是 ref 9、alt 6，VAF 0.4。加上 HP 之後，可以分開看：HP1 有 ref 2、alt 6，HP2 有 ref 7、alt 0，"
         "HP1 的 8 條 read 裡有 6 條帶 alt，比例 0.75；HP1 的 2 條 ref 來自 2 顆正常細胞。這是額外的資訊。"
         "下面是我們的假說：多了這些資訊，能不能減輕上一頁的三個困難，也就是 CCF 估不準、相近的 clone 被併掉、樹形分不出。"
         "可能的理由是：只看 SNV 所在的那條 HP，就不會被另一條沒有 SNV 的 HP 稀釋。但這頁只是假說，還沒有答案。要測這個假說，得先能判斷重建出來的樹對不對，下一頁說明怎麼做。")

write_page("hp-idea", page("hp-idea", TITLE, s, notes=NOTES))
