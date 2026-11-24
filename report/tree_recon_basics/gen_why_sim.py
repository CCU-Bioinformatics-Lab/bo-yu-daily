"""Page 9 (why-sim; after hp-idea since 2026-11-22): real bulk data has no answer key, so judging a reconstruction needs simulated data with a known tree.

Bridge between page 7 (summary: reconstruction is hard) and the CONIPHER simulator page. Sketch approved by the user
2026-11-22 (BRIEF.md "第 7 頁與第 8 頁之間的銜接頁", 7a). All 示意, no numbers.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 456
s = S("why-sim", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


def doc(x, y, label, w=50, h=62):
    s.rect(x, y, w, h, "on", "cellline", r=5, sw=2)
    for i in range(3):
        s.line(x + 10, y + 19 + i * 13, x + w - 10, y + 19 + i * 13, "line2", 2.5)
    s.text(x + w / 2, y + h + 26, label, "s", "middle", "ink")


def soft(x, y):
    s.rect(x, y, 150, 56, "ink", r=10)
    s.text(x + 75, y + 36, "建樹軟體", "b", "middle", "on")


def linear(x, y, r=11, gap=30, op=None, order=(1, 2, 3)):
    pts = [(x, y), (x, y + gap), (x, y + 2 * gap)]
    s.line(*pts[0], *pts[2], "line2", 3, op=op)
    for p, c in zip(pts, order):
        s.circle(*p, r, COL[c], "cellline", 1.5, op=op)


def branch(x, y, r=11, dx=24, gap=52, op=None):
    a, b, c = (x, y), (x - dx, y + gap), (x + dx, y + gap)
    s.line(*a, *b, "line2", 3, op=op)
    s.line(*a, *c, "line2", 3, op=op)
    for p, k in zip((a, b, c), (1, 2, 3)):
        s.circle(*p, r, COL[k], "cellline", 1.5, op=op)


def check(x, y):
    s.path(f"M{x - 10} {y} l7 8 l14 -17", "c4", 4)


# ① real tumour ------------------------------------------------------------------------------------------
R1H = 220
s.rect(0, 0, W, R1H, "panel", r=12)
badge(26, 30, 1)
s.text(50, 38, "真實腫瘤：不知道真正的樹", "h")
tag(s, 1110, 34, "示意", "demo")
cy = 120
for dx, dy, c in [(-20, -14, 1), (14, -18, 2), (-4, 14, 3), (26, 14, 1), (-30, 18, 2)]:
    s.circle(110 + dx, cy + dy, 15, COL[c], "cellline", 1.5)
s.text(110, cy + 70, "腫瘤樣本", "s", "middle", "ink")
s.arrow(160, cy, 222, cy, c="ink2", sw=3)
doc(236, cy - 40, "bulk 定序資料")
s.arrow(300, cy, 362, cy, c="ink2", sw=3)
soft(376, cy - 28)
s.arrow(540, cy, 602, cy, c="ink2", sw=3)
linear(650, cy - 34)
branch(730, cy - 34)
linear(810, cy - 34, order=(1, 3, 2))
s.text(730, cy + 70, "幾棵都說得通的樹", "s", "middle", "ink")
s.text(880, cy + 14, "?", "big", "start", "mut")
s.text(920, cy - 6, "哪一棵是真的？", "t", "start", "mut")
s.text(920, cy + 24, "沒有答案可以比對", "t", "start", "mut")

# ② simulation -------------------------------------------------------------------------------------------
Y2 = R1H + 16
R2H = 220
s.rect(0, Y2, W, R2H, "panel", r=12)
badge(26, Y2 + 30, 2)
s.text(50, Y2 + 38, "模擬：先決定真正的樹，再造資料", "h")
tag(s, 1110, Y2 + 34, "示意", "demo")
cy = Y2 + 112
s.rect(64, cy - 52, 96, 116, "on", "c4", r=10, sw=2.5)
branch(112, cy - 34)
s.text(112, cy + 88, "真值樹（已知）", "s", "middle", "c4")
s.arrow(166, cy, 222, cy, c="ink2", sw=3)
doc(236, cy - 40, "bulk 模擬資料")
s.arrow(300, cy, 362, cy, c="ink2", sw=3)
soft(376, cy - 28)
s.arrow(540, cy, 602, cy, c="ink2", sw=3)
branch(650, cy - 34)
s.text(650, cy + 70, "重建的樹", "s", "middle", "ink")
s.arrow(700, cy, 790, cy, "", c="c4", sw=3, dash=True)
s.text(745, cy - 14, "比對", "s", "middle", "c4")
check(820, cy + 2)
s.xmark(860, cy - 4, 10, "mut", 4)
s.text(890, cy - 6, "對／錯：clone 數、樹形", "t", "start", "ink")
s.text(890, cy + 24, "錯在哪一步", "t", "start", "ink")

# conclusion ---------------------------------------------------------------------------------------------

TITLE = "真實資料沒有標準答案：評估重建要用答案已知的模擬資料"
NOTES = ("上一頁的假說要怎麼測？先要能判斷一個重建方法做得好不好。"
         "上面是真實腫瘤：把腫瘤樣本定序，得到 bulk 資料，交給建樹軟體，會得到好幾棵都和資料說得通的樹。"
         "但真實腫瘤沒有人知道真正的樹長什麼樣子，所以沒有答案可以比對，不知道哪一棵是對的。"
         "下面是模擬：先決定一棵真值樹，再照這棵樹造出 bulk 模擬資料，交給同一個建樹軟體重建，"
         "最後把重建的樹和真值樹比對，就能知道 clone 數、樹形對不對、錯在哪裡。"
         "所以要評估重建方法、或測試加入新資訊有沒有用，需要答案已知的模擬資料。")

write_page("why-sim", page("why-sim", TITLE, s, notes=NOTES))
