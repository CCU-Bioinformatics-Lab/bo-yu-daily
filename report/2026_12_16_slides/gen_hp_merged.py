"""12-16 deck page hp-merged: the 9 of 50 trees where HP pre-clustering still merges two true clones into one cluster
(user 2026-12-15: 「剩下的9棵在hp分群是為甚麼分不好，先分類總類並個別分析」 + 「把這些問題都視覺化到報告，插入在第六頁，
並每個類別畫出一棵樹當作代表」).

Three categories (lab_report/haploclone_reconstruction/2026-12-15_pairs_only/hp_merged9.txt, hp_merged9.py):
  1 幾乎觀測不到   s41, s42, s8   one merged clone has CCF ~0 or 1 SNV          representative s41
  2 CCF 太接近     s24, s4, s28   gap / per-SNV SD (d) < 1                       representative s24
  3 小 clone、差距中等 s25, s34, s60 d 1.0-1.4, small clone (17-37 SNV)         representative s34
Every drawn number is recomputed here from /bip8_disk/boyu114/feature_eval_20261212_data/pairs/s<seed>/in/
(truth_tree.tsv, truth.tsv, data_hp.tsv; own-HP VAF = alt_hpX / (alt_hpX + ref_hpX), X = snv_hp, NA skipped)
and asserted against the values in hp_merged9.txt.
"""
import csv
import math
import random
import statistics as st

from slidekit import S, page, write_page, tag

DATA = "/bip8_disk/boyu114/feature_eval_20261212_data/pairs/s{}/in/"


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def load(seed):
    d = DATA.format(seed)
    tree = {t["clone"]: (t["parent"], float(t["true_ccf"])) for t in rd(d + "truth_tree.tsv")}
    truth = {r["mutation_id"]: r["clone"] for r in rd(d + "truth.tsv")}
    n, alt0, vals = {}, {}, {}
    for r in rd(d + "data_hp.tsv"):
        c = truth[r["mutation_id"]]
        n[c] = n.get(c, 0) + 1
        if int(r["alt_counts"]) == 0:
            alt0[c] = alt0.get(c, 0) + 1
        h = r["snv_hp"]
        if h not in ("HP1", "HP2"):
            continue
        a, rr = int(r["alt_hp" + h[-1]]), int(r["ref_hp" + h[-1]])
        if a + rr:
            vals.setdefault(c, []).append(a / (a + rr))
    return tree, n, alt0, vals


T41, N41, A41, _ = load(41)
T24, N24, _, V24 = load(24)
T34, N34, _, V34 = load(34)

# verify against hp_merged9.txt
assert (round(T41["5"][1], 3), round(T41["1"][1], 4), N41["5"], N41["1"], A41.get("1")) == (0.349, 0.0004, 406, 94, 93)
assert (round(T24["5"][1], 3), round(T24["3"][1], 3), N24["5"], N24["3"], T24["3"][0]) == (0.944, 0.920, 412, 88, "5")
assert (round(T34["5"][1], 3), round(T34["1"][1], 3), N34["5"], N34["1"], T34["1"][0]) == (0.313, 0.190, 481, 19, "4")
M5, M1 = st.mean(V34["5"]), st.mean(V34["1"])
SE = math.hypot(st.pstdev(V34["5"]) / math.sqrt(len(V34["5"])), st.pstdev(V34["1"]) / math.sqrt(len(V34["1"])))
assert (round(M5, 3), round(M1, 3)) == (0.313, 0.202)
print(f"s34 means {M5:.3f} / {M1:.3f}, diff {M5 - M1:.3f}, SE of diff {SE:.4f}, ratio {(M5 - M1) / SE:.1f}")
print("s24 per-SNV SD", round(st.pstdev(V24["5"]), 3), round(st.pstdev(V24["3"]), 3))

W, H = 1200, 584
PW, GAP = 384, 24
s = S("hp-merged", W, H)
rng = random.Random(1)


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


def merged_result(x0, cy, lab):
    """HP clustering result: normal -> trunk -> one merged (half) node."""
    pts = [(x0 + 262, cy), (x0 + 304, cy), (x0 + 346, cy)]
    edge(pts[0], pts[1]); edge(pts[1], pts[2])
    node(*pts[0], 15, "normal"); node(*pts[1], 15, "c1")
    half(*pts[2], 17, "c2", "c3")
    s.text(x0 + 318, cy + 46, lab, "s", "middle", "mut")


def fmt(v):
    return f"{v:.2f}"


TREE_Y = 176
EV_Y = 252          # top of the evidence area
PH = 536            # panel height


def frame(x0, title):
    s.rect(x0, 0, PW, PH, "panel", r=14)
    s.text(x0 + PW / 2, 42, title, "big", "middle", "ink")
    s.text(x0 + PW / 2 - (60 if x0 > 2 * PW else 0), 76, "3 棵（共 50）", "b", "middle", "mut")
    s.text(x0 + 92, 108, "真值", "s", "middle", "ink2")
    s.text(x0 + 304, 108, "HP 分群", "s", "middle", "ink2")
    s.arrow(x0 + 200, TREE_Y, x0 + 238, TREE_Y, None, "ink2", 2.5)
    s.line(x0 + 16, EV_Y - 18, x0 + PW - 16, EV_Y - 18, "line", 2)


def axis(x0, lo, hi, y, ticks):
    def X(v):
        return x0 + 30 + (PW - 60) * (min(max(v, lo), hi) - lo) / (hi - lo)
    s.line(X(lo), y, X(hi), y, "ink2", 2)
    for t in ticks:
        s.line(X(t), y, X(t), y + 7, "ink2", 2)
        s.text(X(t), y + 30, "1.0" if t == 1 else ("0" if t == 0 else f"{t:.1f}"), "n", "middle", "ink2")
    s.text(X(hi), y + 62, "CCF（同 HP 的 VAF）", "s", "end", "ink2")
    return X


def dots(X, vals, y0, y1, col, k):
    pick = vals if len(vals) <= k else rng.sample(vals, k)
    for v in pick:
        s.circle(X(v), y0 + rng.uniform(0, 1) * (y1 - y0), 5.5, col, "on", 1.1, op=.85)
    return len(pick)


def tri(X, v, y, col, label, dx=0):
    x = X(v)
    s.poly([(x - 8, y - 14), (x + 8, y - 14), (x, y - 1)], col)
    s.text(x + dx, y - 21, label, "n", "middle", col)


def tri_up(X, v, y, col, label):
    """True-CCF triangle under a row, pointing up; label to its left."""
    x = X(v)
    s.poly([(x - 8, y + 13), (x + 8, y + 13), (x, y)], col)
    s.text(x - 14, y + 14, label, "n", "end", col)


# ================= panel 1: 幾乎觀測不到 (s41) =================
x0 = 0
frame(x0, "幾乎觀測不到")
n0, n1 = (x0 + 22, TREE_Y), (x0 + 66, TREE_Y)
c5, c1 = (x0 + 116, TREE_Y - 36), (x0 + 116, TREE_Y + 36)
edge(n0, n1); edge(n1, c5); edge(n1, c1, dash=True)
node(*n0, 15, "normal"); node(*n1, 15, "c1"); node(*c5, 15, "c2"); node(*c1, 15, "c3", faint=True)
s.text(c5[0] + 22, c5[1] + 7, fmt(T41["5"][1]), "s", "start", "mut")
s.text(c1[0] + 22, c1[1] + 7, f'{T41["1"][1]:.4f}', "s", "start", "mut")
merged_result(x0, TREE_Y, f'{fmt(T41["5"][1])}＋{T41["1"][1]:.4f}')

# read stack at one SNV of the faint clone: every read is ref (示意 count; real data 93 of 94 SNVs have 0 alt reads)
sx = x0 + 150
s.star(sx, EV_Y + 14, 12, "mut")
node(sx + 34, EV_Y + 14, 11, "c3", faint=True)
for j in range(9):
    y = EV_Y + 38 + j * 16
    s.line(x0 + 52 + (j * 37) % 44, y, x0 + 250 - (j * 23) % 44, y, "ink2", 3)
    s.circle(sx, y, 5.5, "on", "mut", 2.2)
s.line(sx, EV_Y + 30, sx, EV_Y + 180, "line2", 1.5, dash=True)
# legend alt / ref
s.circle(x0 + 290, EV_Y + 60, 6.5, "mut"); s.text(x0 + 302, EV_Y + 67, "alt", "s", "start", "ink")
s.circle(x0 + 290, EV_Y + 96, 5.5, "on", "mut", 2.2); s.text(x0 + 302, EV_Y + 103, "ref", "s", "start", "ink")
tag(s, x0 + 282, EV_Y + 150, "示意", "demo")
s.text(x0 + PW / 2, EV_Y + 238, f'{N41["1"]} 個 SNV 有 {A41["1"]} 個', "h", "middle", "ink")
s.text(x0 + PW / 2, EV_Y + 270, "沒有帶突變的 read", "h", "middle", "ink")

# ================= panel 2: CCF 太接近 (s24) =================
x0 = PW + GAP
frame(x0, "CCF 太接近")
pts = [(x0 + 22 + i * 46, TREE_Y) for i in range(4)]
for a, b in zip(pts, pts[1:]):
    edge(a, b)
for p, c in zip(pts, ["normal", "c1", "c2", "c3"]):
    node(*p, 15, c)
(c2x, c2y), (c3x, c3y) = pts[2], pts[3]
s.path(f"M{c2x},{c2y - 17} Q{(c2x + c3x) / 2},{c2y - 44} {c3x},{c3y - 17}", "mut", 2.5, dash=True)
s.text((c2x + c3x) / 2, c2y - 40, f'差 {T24["5"][1] - T24["3"][1]:.2f}', "s", "middle", "mut")
s.text(c2x - 4, c2y + 40, fmt(T24["5"][1]), "s", "middle", "mut")
s.text(c3x + 8, c3y + 40, fmt(T24["3"][1]), "s", "middle", "mut")
merged_result(x0, TREE_Y, f'{fmt(T24["5"][1])}＋{fmt(T24["3"][1])}')

X = axis(x0, 0.6, 1.0, EV_Y + 210, (0.6, 0.8, 1.0))
R1, R2 = (EV_Y + 50, EV_Y + 104), (EV_Y + 116, EV_Y + 170)
k24 = dots(X, V24["5"], *R1, "c2", 60)
dots(X, V24["3"], *R2, "c3", 60)
tri(X, T24["5"][1], R1[0], "c2", fmt(T24["5"][1]), dx=-18)
tri_up(X, T24["3"][1], R2[1] + 6, "c3", fmt(T24["3"][1]))
s.text(x0 + 30, R1[0] + 34, f'{N24["5"]} 個', "s", "start", "c2")
s.text(x0 + 30, R2[0] + 34, f'{N24["3"]} 個', "s", "start", "c3")
tag(s, x0 + 16, EV_Y + 272, "實際結果", "real")

# ================= panel 3: 小 clone、差距中等 (s34) =================
x0 = 2 * (PW + GAP)
frame(x0, "小 clone、差距中等")
n0, n1 = (x0 + 22, TREE_Y), (x0 + 66, TREE_Y)
c5, c1 = (x0 + 116, TREE_Y - 36), (x0 + 116, TREE_Y + 36)
edge(n0, n1); edge(n1, c5); edge(n1, c1)
node(*n0, 15, "normal"); node(*n1, 15, "c1"); node(*c5, 15, "c2"); node(*c1, 11, "c3")
s.text(c5[0] + 22, c5[1] + 7, fmt(T34["5"][1]), "s", "start", "mut")
s.text(c1[0] + 22, c1[1] + 7, fmt(T34["1"][1]), "s", "start", "mut")
merged_result(x0, TREE_Y, f'{fmt(T34["5"][1])}＋{fmt(T34["1"][1])}')

X = axis(x0, 0.0, 0.8, EV_Y + 210, (0, 0.4, 0.8))
R1, R2 = (EV_Y + 50, EV_Y + 98), (EV_Y + 118, EV_Y + 160)
k34 = dots(X, V34["5"], *R1, "c2", 60)
dots(X, V34["1"], *R2, "c3", 60)
s.text(x0 + PW - 30, R1[0] + 34, f'{N34["5"]} 個', "s", "end", "c2")
s.text(x0 + PW - 30, R2[0] + 34, f'{N34["1"]} 個', "s", "end", "c3")
# group means: dark tick across both rows + ±SE bracket
for m, (ya, yb), col, se in [(M5, R1, "c2", st.pstdev(V34["5"]) / math.sqrt(len(V34["5"]))),
                             (M1, R2, "c3", st.pstdev(V34["1"]) / math.sqrt(len(V34["1"])))]:
    s.rect(X(m - se), ya - 4, X(m + se) - X(m - se), yb - ya + 8, None, "ink", r=2, sw=2)
    s.line(X(m), ya - 8, X(m), yb + 8, "ink", 3.5)
s.text(X(M5), R1[0] - 14, f"平均 {fmt(M5)}", "s", "middle", "ink")
s.text(X(M1), R2[1] + 30, f"平均 {fmt(M1)}", "s", "middle", "ink")
s.text(x0 + PW / 2, EV_Y + 4, f"平均差 {M5 - M1:.2f}，誤差約 {SE:.2f}", "b", "middle", "ink")
tag(s, x0 + 262, 76, "可能可以改", "real")
tag(s, x0 + 16, EV_Y + 272, "實際結果", "real")

s.text(W / 2, H - 12, "同第 7 頁 50 棵：3 個 clone、1000 個 SNV、purity 1.0、40×；HP 預先分群把兩群併成一群的 9 棵",
       "s", "middle", "mute")
print("dots per row:", k24, k34)

NOTES = (
    "第 7 頁那 50 棵裡，HP 預先分群把兩個真正的 clone 併成一群的有 9 棵，這頁把它們分成三類，每類畫一棵當代表。"
    "這裡用 d 表示兩群 CCF 的差距，除以單一 SNV 的 VAF 估不準的程度（標準差）；40× 時同一條 HP 大約只有 20 條 read，單一 SNV 的標準差大約 0.04 到 0.11。"
    "第一類「幾乎觀測不到」3 棵：第 41 棵是分支樹，主幹 CCF 1.0、500 個 SNV，兩個兄弟 0.35（406 個 SNV）和 0.0004（94 個 SNV），"
    "0.0004 那群的 94 個 SNV 有 93 個完全沒有帶突變的 read；第 42 棵兄弟 0.06（306 個）和 0.01（194 個）；"
    "第 8 棵兄弟 0.48 只有 1 個 SNV、0.43 有 499 個。這一類是模擬造成的：真實的 caller 不會叫出沒有 alt read 的 SNV，所以不是分群程式要修的問題。"
    "第二類「CCF 太接近」3 棵，d 都小於 1：第 24 棵是直線樹，0.94（412 個）接 0.92（88 個），只差 0.02，"
    "中間的點圖是實際每個 SNV 的值，兩群完全疊在一起；第 4 棵 0.47（91 個）接 0.38（409 個）；"
    "第 28 棵 0.57（484 個）接 0.49（16 個）。這是 40× 資料本身的上限。"
    "第三類「小 clone、差距中等」3 棵，d 在 1.0 到 1.4：第 34 棵兄弟 0.31（481 個）和 0.19（19 個）；"
    "第 25 棵 0.46（37 個）接 0.31（463 個）；第 60 棵兄弟 0.36（483 個）和 0.25（17 個）。"
    "單看每個點會重疊，但右邊兩群的平均差 0.11，平均的誤差只有約 0.02，大約是 5 倍，"
    "所以用 bootstrap 檢定決定群數的那一步可能太保守，應該看得出是兩群；這還沒驗證，所以標「可能可以改」。"
)

write_page("hp-merged", page("hp-merged", "HP 分相：分群還分不開的 9 棵", s, notes=NOTES))
