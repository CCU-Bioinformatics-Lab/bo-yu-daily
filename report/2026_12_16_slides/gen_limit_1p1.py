"""Page 10 (limit-1p1): 1+1, SNV only, the same 50 trees as pages 6-9: clustering problem vs tree-shape problem
(user 2026-12-13: 「直接說明分群有分群的問題，還有演化樹型」, after rejecting the bar-chart sketch).

Numbers only from lab_report/haploclone_reconstruction/2026-12-12g_1plus1_failures/README.md and autoexp/20261212b
(LOG M1, M2b, outer 3 C; m2/oracle_assign.txt; outer_3/postshape.txt):
- 2026-12-15 later (page 9 redefined: HP + read pair = HP clustering fixed, tree from HP counts + pairs): 26 of 50 right;
  24 wrong = 15 clustering (right with true clusters, 40 of 50) + 9 shape (8 siblings drawn as parent-child, 1 other: s24);
  source lab_report/haploclone_reconstruction/2026-12-15_pairs_only/limit_fixed.txt. Before that (total-VAF tree):
- HP + pairs, haploclone seed 1 (2026-12-15, user: unify pages 6-10 on seed 1; was 3-seed majority 25 = 13 + 12):
  28 of 50 right; 15 wrong because of clustering (right once given true clusters); 7 still wrong with true clusters
  (5 siblings drawn as parent-child, 2 other: s20, s24). Source lab_report/haploclone_reconstruction/2026-12-15_pairs_only/limit_seed1.txt.
- per-SNV assignment with the TRUE CCFs and proportions: one-to-one only 37 of 50.
- example tree s10: clone CCF 0.82 (399 SNVs) under clone CCF 0.89 (101 SNVs); with true parameters the 0.89 clone keeps 5 SNVs.
  Histogram = per-SNV alt fraction on its own haplotype (= CCF estimate in 1+1), from
  /bip8_disk/boyu114/feature_eval_20261212_data/hp/s10/in/data_hp.tsv, bins of 0.05 from 0.5 to 1.0 (no SNV of these two below 0.5).
- tree shape with true clusters (20 kb, 5 per Mb): posterior mass of the true shape 0.3-0.7 in 17 of 50 trees (13 branching, 4 linear).
  Example s5: siblings CCF 0.32 and 0.05, samples 6061 branching vs 5939 linear.
"""
import math

import slidekit
from slidekit import S, page, write_page, tag

W, H = 1200, 550
s = S("limit-1p1", W, H + 48)

A = [2, 5, 14, 14, 43, 73, 93, 85, 43, 27]   # CCF 0.82 clone, 399 SNVs
B = [0, 0, 2, 0, 4, 7, 9, 23, 39, 17]        # CCF 0.89 clone, 101 SNVs
assert sum(A) == 399 and sum(B) == 101


def node(x, y, r, col):
    if col == "normal":
        s.circle(x, y, r, "normal", "cellline", 2)
    else:
        s.circle(x, y, r, col, "on", 2)


def edge(a, b, r):
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * r, a[1] + dy / d * r, b[0] - dx / d * r, b[1] - dy / d * r, "line2", 3.5)


# Pure picture (user 2026-12-13: 只要簡單圖示，不要文字; then 數字去掉: no 13/50, 17/50 counts): sentences live in NOTES only.
# ---------------- left: clustering (user 2026-12-13: only "two clones easily merged into one"; no middle figure) ----------------
s.rect(0, 0, 585, H, "panel", r=14)
s.text(30, 48, "分群", "h", "start", "ink")
CX, R2 = 300, 30
node(CX - 90, 200, R2, "c3"); s.text(CX - 90, 262, "0.89", "b", "middle", "mut")
node(CX + 90, 200, R2, "c2"); s.text(CX + 90, 262, "0.82", "b", "middle", "mut")
s.arrow(CX, 300, CX, 350, None, "ink2", 3, head=10)
r = 36
s.raw(f'<path d="M{CX},{410 - r} A{r},{r} 0 0 0 {CX},{410 + r} Z" fill="var(--c2)"/>')
s.raw(f'<path d="M{CX},{410 - r} A{r},{r} 0 0 1 {CX},{410 + r} Z" fill="var(--c3)"/>')
s.circle(CX, 410, r, None, "ink2", 3)
s.text(CX, 410 + r + 32, "0.83", "b", "middle", "mut")  # user 2026-12-13; SNV-weighted mean (399 x 0.82 + 101 x 0.89) / 500 = 0.834

# ---------------- right: tree shape ----------------
s.rect(615, 0, 585, H, "panel", r=14)
s.text(645, 48, "樹形", "h", "start", "ink")
r = 22
n, c1, c2, c3 = (670, 230), (742, 230), (814, 176), (814, 284)
for a, b in [(n, c1), (c1, c2), (c1, c3)]:
    edge(a, b, r)
for p, c in [(n, "normal"), (c1, "c1"), (c2, "c2"), (c3, "c3")]:
    node(*p, r, c)
s.text(844, 183, "0.32", "b", "start", "mut")
s.text(844, 291, "0.05", "b", "start", "mut")
s.text(742, 390, "51%", "big", "middle", "ink")
s.text(930, 242, "≈", "big", "middle", "ink2")
pts = [(985 + i * 62, 230) for i in range(4)]
for a, b in zip(pts, pts[1:]):
    edge(a, b, r)
for p, c in zip(pts, ["normal", "c1", "c2", "c3"]):
    node(*p, r, c)
s.text(pts[2][0], 280, "0.32", "b", "middle", "mut")
s.text(pts[3][0], 280, "0.05", "b", "middle", "mut")
s.text(1078, 390, "49%", "big", "middle", "ink")

tw = slidekit.lib.width("實際結果", slidekit.SIZES["s"]) + 24
tag(s, W - tw, H + 36, "實際結果", "real")

NOTES = ("這頁回答：最簡單的 1+1、只有 SNV，同樣那 50 棵，剩下的錯是誰的問題。"
         "給 HP 加讀數配對（同第 21 頁，同一份 HP 分群）是 26 棵全對；錯的 24 棵，15 棵是分群、9 棵是樹形。"
         "左邊是分群。一棵實際的樹有 CCF 0.89 和 0.82 兩個 clone；兩個 clone 的 CCF 太接近，每個 SNV 的讀數分不出它屬於哪一群，最後被合併成一群，CCF 大約 0.83。"
         "就算把真的 CCF 和比例都告訴它，逐個 SNV 去分，0.89 那群 101 個 SNV 也只分到 5 個。"
         "分群錯的 15 棵，給正確分群就全部救回，所以這部分是每個 SNV 讀數不夠，不是樹的問題。"
         "右邊是樹形。另一棵樹，兩個兄弟 CCF 0.32 和 0.05，加起來不到 1，排成分支或直線都符合；"
         "兄弟之間沒有讀數配對時，兩種樹的機率大約各半。給正確分群仍錯 9 棵，其中 8 棵是兄弟被排成父子。"
         "固定參數：3 個 clone、1000 個 SNV、purity 1.0、40×、無拷貝數事件、無定序錯誤；讀長 20 kb、每 Mb 5 個 SNV。")

write_page("limit-1p1", page("limit-1p1", "1+1 只有 SNV：分群和樹形都到資料上限", s, notes=NOTES))
