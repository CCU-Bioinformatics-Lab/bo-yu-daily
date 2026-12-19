"""12-16 deck page hp-merged: the 9 of 50 trees that HP-only clustering merges (user 2026-12-19: HP information only, simpler
picture, keep only the key numbers and words).

Counts: hp_merged_5draws.tsv = same 50 trees, reads simulated 5 times, no read errors, clustering on SNVs with >= 1 alt read
(autoexp/20261218, arm hp1). A tree is listed when at least 3 of the 5 runs merge two clones.
  CCF 太接近         6 trees (4, 10, 24, 28, 39, 42): gap 0.02-0.09, drawn s24
  小 clone、SNV 太少  3 trees (25, 34, 60): gap 0.11-0.15, small clone 17-37 SNVs, drawn s34
The 12-15 version (3 categories with dot plots, one run) is in git history.
"""
import csv
import math

from slidekit import S, page, write_page

ROWS = {int(r["tree"]): r for r in csv.DictReader(open("hp_merged_5draws.tsv"), delimiter="\t")}
CLOSE, SMALL = (24, 28, 4, 10, 39, 42), (34, 60, 25)
gap = {t: round(float(r["ccf_a"]) - float(r["ccf_b"]), 2) for t, r in ROWS.items()}
small = {t: min(int(r["snv_a"]), int(r["snv_b"])) for t, r in ROWS.items()}
assert sorted(CLOSE + SMALL) == sorted(ROWS) and all(int(r["hp_wrong_of5"]) >= 3 for r in ROWS.values())
assert (min(gap[t] for t in CLOSE), max(gap[t] for t in CLOSE)) == (0.02, 0.09)
assert (min(gap[t] for t in SMALL), max(gap[t] for t in SMALL)) == (0.11, 0.15)
assert (min(small[t] for t in SMALL), max(small[t] for t in SMALL)) == (17, 37)

W, H = 1200, 490
PW, GAP, PH = 588, 24, 486
s = S("hp-merged", W, H)


# ---- helpers (same look as gen_hp_gaps.py) ----
def node(x, y, r, col, faint=False):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    elif faint:
        s.circle(x, y, r, col, col, 2.5, dash=True, op=.35)
    else:
        s.circle(x, y, r, col, "on", 2)


def half(x, y, r, left, right, sw=3):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def edge(a, b, r=15, dash=False):
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * r, a[1] + dy / d * r, b[0] - dx / d * r, b[1] - dy / d * r, "line2", 3.5, dash)


R, TY = 26, 232


def panel(x0, title, n, small_clone, la, lb, key):
    s.rect(x0, 0, PW, PH, "panel", r=14)
    s.text(x0 + PW / 2, 52, title, "big", "middle", "ink")
    s.text(x0 + PW / 2, 94, f"{n} 棵", "big", "middle", "mut")
    s.text(x0 + 150, 146, "真值", "h", "middle", "ink2")
    s.text(x0 + 462, 146, "HP 分群", "h", "middle", "ink2")
    # clusters only, no tree edges (user 2026-12-19: 第7、9頁都改成只畫分群，不要連線)
    r3 = 18 if small_clone else R
    for dx, c, r in ((62, "c1", R), (150, "c2", R), (238, "c3", r3)):
        node(x0 + dx, TY, r, c)
    s.text(x0 + 150, TY + 64, la, "h", "middle", "c2")
    s.text(x0 + 238, TY + 64, lb, "h", "middle", "c3d")
    s.arrow(x0 + 306, TY, x0 + 360, TY, None, "ink2", 4, head=14)
    node(x0 + 418, TY, R, "c1"); half(x0 + 506, TY, R + 2, "c2", "c3")
    s.text(x0 + 506, TY + 64, "併成一群", "h", "middle", "mut")
    for j, t in enumerate(key):
        s.text(x0 + PW / 2, 380 + j * 46, t, "big", "middle", "ink")


panel(0, "CCF 太接近", 6, False, "0.94", "0.92", ["CCF 只差 0.02–0.09"])
panel(PW + GAP, "小 clone、SNV 太少", 3, True, "0.31", "0.19", ["小的那群只有 17–37 個 SNV", "CCF 差 0.11–0.15"])

NOTES = (
    "這頁只看 HP 資訊的分群。和第 10 頁同樣的 50 棵樹，沒有讀錯，read 重新模擬 5 次，群數對 38 到 43 棵。"
    "5 次裡至少錯 3 次的有 9 棵，全都是把兩個 clone 併成一群，原因分兩種。"
    "左邊 6 棵是 CCF 太接近，只差 0.02 到 0.09。圖上是第 24 棵，0.94 和 0.92，兩群的 SNV 比例幾乎一樣，看不出是兩群。"
    "右邊 3 棵差距比較大，0.11 到 0.15，但是小的那群只有 17 到 37 個 SNV，太少，就被大的那群蓋過去。圖上是第 34 棵，0.31 和 0.19。圖上一個圓就是一群，這頁只看分群，不看演化樹。"
    "幾乎看不到的 clone 不算錯，所以比第 6 頁單次的 41 棵寬一點。"
)

write_page("hp-merged", page("hp-merged", "HP 分相：分群還分不開的 9 棵", s, notes=NOTES))
