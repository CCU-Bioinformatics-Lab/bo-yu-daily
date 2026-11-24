"""Page 10 (need-sim): what the simulated data must contain, and why we start from CONIPHER and add HP.

Bridge page 7c (sketch approved 2026-11-22). Facts:
  CONIPHER simulator: random truth tree (S2) and bulk ref/alt counts (S8-S9); diplosim/docs/conipher_steps.md.
  CONIPHER puts every SNV on allele A and outputs total counts only (conipher_steps.md S6, evolution.py:115);
  no read is labelled HP1/HP2.
  One bulk sample: CONIPHER has n_samples (simulate.py:13-46); diplosim fixes one sample (DECISIONS 2026-10-29).
  diplosim: each SNV on HP1 or HP2 with probability 1/2 and per-HP ref/alt (DECISIONS 2026-11-12).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 380
s = S("need-sim", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}


def check(x, y):
    s.path(f"M{x - 12} {y} l8 10 l17 -21", "c4", 5)


def doc(x, y, w=40, h=50):
    s.rect(x, y, w, h, "on", "cellline", r=5, sw=2)
    for i in range(3):
        s.line(x + 8, y + 15 + i * 11, x + w - 8, y + 15 + i * 11, "line2", 2.5)


def mini_tree(x, y):
    a, b, c = (x, y), (x - 20, y + 40), (x + 20, y + 40)
    s.line(*a, *b, "line2", 3)
    s.line(*a, *c, "line2", 3)
    for p, k in zip((a, b, c), (1, 2, 3)):
        s.circle(*p, 10, COL[k], "cellline", 1.5)


s.rect(0, 0, W, 380, "panel", r=12)
C1, C2 = 760, 1000
s.text(40, 46, "模擬資料需要", "h", "start", "ink")
s.text(C1, 46, "CONIPHER", "h", "middle", "ink")
s.text(C1, 72, "附帶的模擬程式", "s", "middle", "ink2")
s.text(C2, 46, "diplosim", "h", "middle", "hp1")
s.text(C2, 72, "（我們的）", "s", "middle", "ink2")
tag(s, 200, 40, "依程式碼核對", "real")
rows = [
    ("tree", "真值演化樹", "先隨機決定，當答案", True),
    ("doc", "一份 bulk 的 ref／alt 計數", "給建樹軟體的輸入", True),
    ("hp", "SNV 隨機落在 HP1 或 HP2（各 50%），分 HP 計數", "CONIPHER：SNV 一律放在同一條染色體，只給總數", False),
]
for j, (icon, name, sub, conipher) in enumerate(rows):
    y = 120 + j * 90
    s.line(24, y - 20, W - 24, y - 20, "line", 1.5)
    if icon == "tree":
        mini_tree(70, y + 2)
    elif icon == "doc":
        doc(50, y + 2)
    else:
        s.bar(40, y + 14, 60, "hp1", 12)
        s.bar(40, y + 36, 60, "hp2", 12)
        s.star(70, y + 20, 8)
    s.text(130, y + 28, name, "t", "start", "ink")
    s.text(130, y + 56, sub, "s", "start", "ink2")
    if conipher:
        check(C1, y + 30)
    else:
        s.xmark(C1, y + 26, 13, "mut", 5)
    check(C2, y + 30)
    if not conipher:
        s.text(C2 + 24, y + 36, "新加", "s", "start", "hp1")


TITLE = "需要的模擬資料：真值樹＋bulk 計數＋HP；CONIPHER 缺 HP"
NOTES = ("這頁說明我們需要什麼樣的模擬資料，以及為什麼從 CONIPHER 開始改。"
         "前兩頁說：要測加 HP 有沒有用，需要答案已知的模擬資料。所以模擬資料要有三樣東西。第一，真值演化樹，當作答案。第二，一份 bulk 樣本的 ref 和 alt 計數，給建樹軟體當輸入。"
         "第三，每個 SNV 要落在 HP1 或 HP2，並且能分 HP 計數。"
         "CONIPHER 附帶的模擬程式有前兩樣，但它把 SNV 一律放在同一條染色體上，只輸出總計數，沒有 HP。注意這裡說的是 CONIPHER 附帶的模擬程式，不是它的建樹工具。"
         "我們的 diplosim 三樣都有，第三樣是新加的。"
         "所以做法是沿用 CONIPHER 的步驟，只多加 HP。下一頁先看 CONIPHER 怎麼造出真值和資料。")

write_page("need-sim", page("need-sim", TITLE, s, notes=NOTES))
