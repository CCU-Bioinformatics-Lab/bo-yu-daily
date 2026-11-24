"""Page 13 (redrawn 2026-11-22 as ~90% figure; borrows Gerlinger 2012 NEJM Fig 2B-C region x mutation
presence heat map + tree, and Jamal-Hanjani 2017 NEJM Fig 1B multi-region sampling)
Page 13 (truncal-tx): evidence for the truncal SNV share: TRACERx421 lung cancer, 383 patients.

Sketch approved by the user 2026-11-22 (BRIEF.md "新頁 truncal-evidence"), placed after fixed-sim.
Data: research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/data/TRACERx_data.tsv (commit 8e84fb7),
  one row per region; %MutTruncal is per patient. 383 patients; regions per patient 2-13, median 3 (NSamples).
  %MutTruncal >= 0.5: 285 (3 exactly 0.5); < 0.5: 98; median 0.69. Recomputed 2026-11-22.
Source of the table: Frankell 2023 Nature Methods (PMC10115649), "we set a number of minimum threshold values from
  which to sample the TRACERx 421 sequencing data ... proportion of truncal mutations <90%"; the same thresholds are in
  src/make_simulation.py. Truncal definition, same paper: "truncal mutations are defined as clonal mutations in every
  tumour region". See research/literature/surveys/truncal_fraction_2026-11-21/summary.md (2026-11-22 section).
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 560
s = S("truncal-tx", W, H)
BINS = [5, 16, 21, 29, 27, 50, 50, 60, 69, 56]  # patients per 0.1 bin of %MutTruncal (0.5 counted right); recomputed


def badge(x, y, n):
    s.circle(x, y, 15, "ink")
    s.text(x, y + 7, str(n), "b", "middle", "on")


TOP = 250
# ① one tumour, three regions ----------------------------------------------------------------------------
P1 = 330
s.rect(0, 0, P1, TOP, "panel", r=12)
badge(26, 30, 1)
s.text(50, 38, "肺腫瘤切 3 塊定序", "h")
cx, cy, R = 120, 140, 70
s.path(f"M{cx} {cy} L{cx - R} {cy} A{R} {R} 0 0 1 {cx + R} {cy} Z", "cellline", 2, fill="c1", op=.35)
s.path(f"M{cx} {cy} L{cx - R} {cy} A{R} {R} 0 0 0 {cx} {cy + R} Z", "cellline", 2, fill="c2", op=.35)
s.path(f"M{cx} {cy} L{cx} {cy + R} A{R} {R} 0 0 0 {cx + R} {cy} Z", "cellline", 2, fill="c3", op=.35)
for x, y, lab in [(cx, cy - 30, "R1"), (cx - 30, cy + 38, "R2"), (cx + 30, cy + 38, "R3")]:
    s.text(x, y + 7, lab, "b", "middle", "ink")
for k, (y, c) in enumerate([(98, "c1"), (140, "c2"), (182, "c3")]):
    s.arrow(cx + R + 10, y, cx + R + 44, y, c="ink2", sw=2.5)
    for j in range(3):
        s.line(cx + R + 54, y - 8 + j * 8, cx + R + 124, y - 8 + j * 8, c, 3)
s.text(cx + R + 89, 226, "short read", "s", "middle", "ink2")

# ② CONIPHER rebuilds each patient's tree from the real data, then counts main clone SNVs (user 2026-11-22) ---
X2 = P1 + 16
s.rect(X2, 0, W - X2, TOP, "panel", r=12)
badge(X2 + 26, 30, 2)
s.text(X2 + 50, 38, "CONIPHER 重建樹，數 main clone SNV", "h")
tag(s, W - 90, 34, "示意", "demo")
cy2 = 140
for k, c in enumerate(("c1", "c2", "c3")):  # three region data files
    x, y = X2 + 30 + k * 14, cy2 - 40 + k * 10
    s.rect(x, y, 40, 52, "on", c, r=5, sw=2.5)
    for j in range(3):
        s.line(x + 8, y + 15 + j * 11, x + 32, y + 15 + j * 11, "line2", 2.5)
s.text(X2 + 72, cy2 + 70, "R1–R3 資料", "s", "middle", "ink2")
s.arrow(X2 + 126, cy2, X2 + 168, cy2, c="ink2", sw=3)
s.rect(X2 + 176, cy2 - 26, 130, 52, "ink", r=10)
s.text(X2 + 241, cy2 + 8, "CONIPHER", "b", "middle", "on")
s.arrow(X2 + 312, cy2, X2 + 354, cy2, c="ink2", sw=3)
# reconstructed tree: main clone (4 SNVs) at the trunk, two branches with 1 SNV each
tx = X2 + 420
root, n1 = (tx, 66), (tx, 150)
la, lb = (tx - 46, 206), (tx + 46, 206)
s.line(*root, *n1, "c4", 7)
s.line(*n1, *la, "line2", 4)
s.line(*n1, *lb, "line2", 4)
s.circle(*root, 9, "normal", "cellline", 1.5)
for j in range(4):
    s.star(tx - 20, 82 + j * 18, 8)
s.star((n1[0] + la[0]) / 2 - 14, (n1[1] + la[1]) / 2, 8)
s.star((n1[0] + lb[0]) / 2 + 14, (n1[1] + lb[1]) / 2, 8)
s.text(tx + 14, 112, "main clone", "s", "start", "c4")
s.arrow(tx + 120, cy2, tx + 160, cy2, c="ink2", sw=3)
fx = tx + 178
s.text(fx + 70, cy2 - 14, "★ 4", "big", "middle", "c4")
s.line(fx, cy2, fx + 140, cy2, "ink", 2)
s.text(fx + 70, cy2 + 32, "★ 6", "big", "middle", "ink")
s.text(fx + 70, cy2 + 66, "≈ 0.67", "b", "middle", "ink")
s.text(fx + 70, cy2 + 92, "每位病人一個值", "s", "middle", "ink2")

# ③ histogram of 383 patients -------------------------------------------------------------------------------
Y3 = TOP + 16
s.rect(0, Y3, W, H - Y3, "panel", r=12)
badge(26, Y3 + 30, 3)
s.text(50, Y3 + 38, "TRACERx 383 位病人的 main clone 比例", "h")
tag(s, W - 196, Y3 + 34, "實際結果（重算）", "real")
ax0, ax1, base, top = 200, 1000, H - 56, Y3 + 74
mx = max(BINS)
bw = (ax1 - ax0) / 10
for i, n in enumerate(BINS):
    h = (base - top) * n / mx
    s.rect(ax0 + i * bw + 3, base - h, bw - 6, h, "c4" if i >= 5 else "line2", r=2)
    s.text(ax0 + i * bw + bw / 2, base - h - 6, str(n), "s", "middle", "ink2")
s.line(ax0, base, ax1, base, "ink2", 2)
for v in (0, 0.5, 1):
    s.text(ax0 + v * (ax1 - ax0), base + 24, f"{v:g}", "s", "middle", "ink2")
s.text(ax1 + 24, base + 24, "main clone 比例", "s", "start", "ink")
s.text(ax0 - 16, top + 6, "病人數", "s", "end", "ink")
x5 = ax0 + 0.5 * (ax1 - ax0)
s.line(x5, top - 10, x5, base, "mut", 2.5, dash=True)
s.text(x5 - 8, top - 16, "CONIPHER 0.5", "s", "end", "mut")
xm = ax0 + 0.69 * (ax1 - ax0)
s.poly([(xm, base + 2), (xm - 9, base + 16), (xm + 9, base + 16)], "ink")
s.text(xm + 14, base + 16, "中位 0.69", "s", "start", "ink")
s.text(ax0 + 2.5 * bw, top + 34, "98 位", "big", "middle", "ink2")
s.text(ax1 + 30, top + 34, "285 位", "big", "start", "c4")
s.text(ax1 + 30, top + 64, "≥ 0.5", "t", "start", "c4")
s.text(ax0 + 2.5 * bw, top + 64, "< 0.5", "t", "middle", "ink2")

TITLE = "TRACERx 肺癌 383 位病人：285 位的 main clone SNV ≥ 50%"
NOTES = ("這頁補充上一頁「main clone SNV 比例 50%」這個參數和真實病人比起來如何。"
         "左上：TRACERx 是非小細胞肺癌的研究，每位病人的一顆腫瘤切成好幾塊，每一塊各自做 short read 的全外顯子定序。"
         "我們用的這批資料有 383 位病人，每人 2 到 13 塊，中位數 3 塊。"
         "右上：每位病人的 main clone 比例怎麼來？TRACERx 團隊用 CONIPHER 拿病人的真實資料重建演化樹，"
         "樹最上面那一群就是 main clone，數它有幾個 SNV，再除以全部 SNV。圖中例子是 6 個 SNV 裡有 4 個在 main clone，約 0.67。"
         "所以這個比例是重建出來的結果，不是直接量到的真值。"
         "下面是重算 383 位病人的直方圖，每 0.1 一格：main clone 比例大於等於 50% 的有 285 位，約 74%；小於 50% 的有 98 位，約 26%；中位數 0.69。"
         "所以 0.5 不算錯，但落在偏低、異質性高的那一端。"
         "資料來源：這張表在 CONIPHER 的模擬工具裡，TRACERx421 論文（Frankell 2023）寫明模擬參數是從 TRACERx 421 的定序資料取樣，"
         "門檻和程式一致。限制有兩個：這是 short read 的多區域資料，只當背景，不當 diplosim 要對齊的目標；"
         "另外定序深度有限時，低比例的 subclonal 突變容易漏掉，main clone 比例可能偏高。")

write_page("truncal-tx", page("truncal-tx", TITLE, s, notes=NOTES))
