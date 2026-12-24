"""12-23 deck page ccf-gap: the information limit of HP pre-clustering — two clones whose CCFs differ by less than
about 0.12 are almost always merged (user 2026-12-15: 「資訊上限做一頁示意圖表示證據：兩相近 clone 的 CCF 如果小於一個值，
就幾乎會合併了，證明真的沒資訊了，插入到第七頁，一樣是全圖片表示」).

Main chart (實際結果): lab_report/haploclone_reconstruction/2026-12-15_ccf_gap_limit/summary.txt — diplosim --design
linear tree, trunk CCF 1.0 -> A 0.6 -> B 0.6 - gap; B has 250 SNVs (equal) or 25 (small); 1000 SNVs, 1+1, purity 1.0,
40x; 20 seeds per point; y = trees where B's SNVs mostly sit in A's cluster.
Rug: the 6 of 50 batch trees merged by HP pre-clustering (README.md of that folder; the 3 unobservable ones excluded).
Side panels (示意): per-SNV own-HP VAF = Binomial(20, CCF) / 20 with a fixed seed (20 reads per HP at 40x).
"""
import random

from slidekit import S, page, write_page, tag

GAPS = [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30]
EQUAL = [20, 20, 19, 16, 17, 15, 5, 1, 0, 0]     # B 250 SNVs
SMALL = [20, 20, 20, 20, 20, 20, 19, 16, 9, 3]   # B 25 SNVs
REAL = [(24, 0.024, 88), (28, 0.080, 16), (4, 0.091, 91), (60, 0.108, 17), (34, 0.124, 19), (25, 0.149, 37)]
assert len(GAPS) == len(EQUAL) == len(SMALL)

W, H = 1200, 552
s = S("ccf-gap", W, H)

# ---------------- main chart ----------------
PX0, PX1 = 92, 692          # x = 0 .. 0.30
PY0, PY1 = 448, 78          # y = 0 .. 20


def X(g):
    return PX0 + (PX1 - PX0) * g / 0.30


def Y(n):
    return PY0 + (PY1 - PY0) * n / 20


# zones
# user 2026-12-15: 「刪掉綠線比較」 -> only the small-clone curve; merged zone up to 0.20 (16-20 of 20)
s.rect(X(0), PY1 - 6, X(0.20) - X(0), PY0 - PY1 + 6, "hl", r=0, op=.75)
s.rect(X(0.25), PY1 - 6, X(0.30) - X(0.25), PY0 - PY1 + 6, "c6", r=0, op=.10)
s.text((X(0) + X(0.20)) / 2, PY1 - 18, "幾乎都併成一群", "h", "middle", "ink")
s.text((X(0.25) + X(0.30)) / 2, PY1 - 44, "開始分開", "s", "middle", "c6")
s.text((X(0.25) + X(0.30)) / 2, PY1 - 18, "0.25–0.30", "n", "middle", "c6")

# axes
for n in (0, 5, 10, 15, 20):
    s.line(PX0, Y(n), PX1, Y(n), "line", 1.2)
    s.text(PX0 - 12, Y(n) + 6, str(n), "n", "end", "ink2")
s.line(PX0, PY0, PX1, PY0, "ink2", 2)
s.line(PX0, PY0, PX0, PY1 - 6, "ink2", 2)
for g in (0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30):
    s.line(X(g), PY0, X(g), PY0 + 7, "ink2", 2)
    s.text(X(g), PY0 + 30, "0" if g == 0 else f"{g:.2f}", "n", "middle", "ink2")
s.text((PX0 + PX1) / 2, PY0 + 64, "兩個 clone 的 CCF 差", "b", "middle", "ink")
yc = (PY0 + PY1) / 2
s.raw(f'<text x="34" y="{yc:.1f}" class="b" text-anchor="middle" transform="rotate(-90 34 {yc:.1f})">'
      "被併成一群（棵，共 20）</text>")

# curves
for vals, col in ((SMALL, "c6"),):
    pts = [(X(g), Y(v)) for g, v in zip(GAPS, vals)]
    s.path("M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts), col, 4)
    for x, y in pts:
        s.circle(x, y, 6, col, "on", 1.8)

# direct labels at line ends
s.text(PX1 + 28, Y(SMALL[-1]) - 22, "小 clone", "b", "start", "c6")
s.text(PX1 + 28, Y(SMALL[-1]) + 2, "25 個 SNV", "s", "start", "c6")


# rug: the 6 real merged trees (merged-node icon = half-coloured circle)
def half(x, y, r, left, right, sw=2):
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


RY = Y(1.3)
for _, g, _ in REAL:
    s.line(X(g), RY + 11, X(g), PY0, "ink2", 1.5)
    half(X(g), RY, 10, "c2", "c3")
lab = "50 棵裡被合併的 6 棵"
s.text(PX0 + 12, RY - 30, lab, "b", "start", "ink")
from lib import width  # noqa: E402
tag(s, PX0 + 22 + width(lab, 20), RY - 30, "實際結果", "real")

# ---------------- side: two schematic dot clouds ----------------
rng = random.Random(7)
SX0, SX1 = 868, 1196


def SXv(v):
    return SX0 + 22 + (SX1 - SX0 - 44) * v


def mini(y0, gap, merged):
    s.rect(SX0, y0, SX1 - SX0, 232, "panel", r=14)
    s.text(SX0 + 20, y0 + 36, f"差 {gap:.2f}", "big", "start", "ink")
    tag(s, SX1 - 82, y0 + 34, "示意", "demo")
    for row, (ccf, col) in enumerate(((0.6, "c2"), (0.6 - gap, "c3"))):
        ya = y0 + 58 + row * 44
        for _ in range(30):
            v = sum(rng.random() < ccf for _ in range(20)) / 20
            s.circle(SXv(v) + rng.uniform(-3, 3), ya + rng.uniform(4, 34), 5, col, "on", 1, op=.85)
    ay = y0 + 158
    s.line(SXv(0), ay, SXv(1), ay, "ink2", 2)
    for t in (0, 0.5, 1):
        s.line(SXv(t), ay, SXv(t), ay + 6, "ink2", 2)
        s.text(SXv(t), ay + 26, {0: "0", 0.5: "0.5", 1: "1.0"}[t], "n", "middle", "ink2")
    s.text(SX0 + 20, y0 + 214, "同 HP 的 VAF", "s", "start", "ink2")
    # result
    cx = SX1 - 84
    s.arrow(cx - 64, y0 + 207, cx - 34, y0 + 207, None, "ink2", 2.5)
    if merged:
        half(cx, y0 + 207, 14, "c2", "c3", 2.5)
        s.text(cx + 22, y0 + 214, "1 群", "s", "start", "mut")
    else:
        s.circle(cx - 8, y0 + 207, 11, "c2", "on", 2)
        s.circle(cx + 18, y0 + 207, 11, "c3", "on", 2)
        s.text(cx + 34, y0 + 214, "2 群", "s", "start", "c4")


mini(30, 0.04, True)
mini(286, 0.25, False)

s.text(W / 2, H - 10, "設計樹：主幹 1.0 → 0.6 → 0.6 − 差；1000 個 SNV、purity 1.0、40×；每個點 20 棵",
       "s", "middle", "mute")

NOTES = (
    "這頁用設計好的樹測 HP 預先分群的資訊上限。樹是一條直線：主幹 CCF 1.0，接 clone A 0.6，再接 clone B，B 的 CCF 是 0.6 減去一個差；"
    "共 1000 個 SNV、purity 1.0、40×，每個差做 20 棵，縱軸是 20 棵裡 A 和 B 被併成一群的棵數。"
    "線是小 clone，只有 25 個 SNV：差 0.20 以內 20 棵裡併了 16 到 20 棵，差 0.25 還有 9 棵，差 0.30 才大多分開。"
    "單一 SNV 在同一條 HP 上的 VAF 標準差約 0.11（40× 時一條 HP 約 20 條 read），差 0.20 大約只有兩個標準差。"
    "（對照：兩群一樣大、各 250 個 SNV 時，差 0.12 以內也幾乎都併成一群，0.20 以上才分開；投影片上拿掉這條線。）"
    "右邊是示意：差 0.04 時兩群的點完全疊在一起，只能分成一群；差 0.25 時兩團分開，分成兩群。"
    "下面半邊顏色的圓是前面那 50 棵裡真的被合併的 6 棵，排除 3 棵幾乎觀測不到的，位置是它們實際的 CCF 差，"
    "第 24 棵 0.024、第 28 棵 0.080、第 4 棵 0.091、第 60 棵 0.108、第 34 棵 0.124、第 25 棵 0.149，全部落在會被合併的範圍。"
    "另外兩個檢查：直接從真值出發擬合三群，似然只比兩群好一點，兩倍差 0.3 到 2.3；放寬群數檢定也救不回這幾棵，只會把別的樹多切。"
    "所以 40× 時是資料裡的資訊不夠，不是程式的問題。"
)

write_page("ccf-gap", page("ccf-gap", "HP 分相：CCF 差太小就分不開", s, notes=NOTES))
