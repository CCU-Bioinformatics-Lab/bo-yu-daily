"""Page 9 (pair-cluster): read pairs used in the clustering itself (user 2026-12-15: 「延伸第七頁的報告，檢查一樣用第八頁參數，
來統計只用 hp 來分群和 read-pair 分群的差異數值」; 插入新一頁). Pure picture: table left, why-not panel right.

Numbers only from lab_report/haploclone_reconstruction/2026-12-15_pairs_only/ (cluster_only.txt, summary_pairclust.txt,
why_pairclust.txt, summary_dense.txt): same 50 trees as pages 6/9 (read 20 kb, 5 SNV per Mb, 3 clones, 1000 SNVs,
purity 1, 40x), clustering only.
HP only / pair refine / refine + split: clone count right 41 / 39 / 40; one-to-one 33 / 30 / 31; merged 9 / 11 / 10;
SNVs in their clone's cluster 94.4 / 94.3 / 94.5 %; exact tree (tree always from pairs) 26 / 23 / 23.
Anchored refine = HP-only numbers (41 / 33 / 9 / 94.5 % / 26). One-to-one paired: refine vs HP 0:3 (s3, s16, s38),
refine + split vs HP 1:3. SNVs with >= 1 pair about 9 % (about 93 of 1000 per tree). s3: refine moved 98 SNVs,
only 6 of them have a pair. Dense (100 kb reads, 25 SNV per Mb, 90 % of SNVs paired): exact 30 -> 36 (refine + split).
2026-12-15: 4th column 錨定修正 (user: 「好，加錨定修正那欄」); then only HP vs anchored, right panel = one picture
(SNVs ~400 kb apart on one HP, 20 kb reads rarely cover two) (user: 「刪掉中間兩欄，右邊的圖改成更簡單的示意圖」).

2026-12-19 (user: 第 13 頁換成新數字): old result 41 vs 41 (anchored refine) replaced by lab_report/haploclone_reconstruction/
2026-12-19_joint_same_reads: same 50 trees, no read errors, counts and pairs from the same reads, reads simulated 5 times.
HP only 39 41 38 40 38; HP + read-pair joint model 44 48 45 47 46. Telling reads in the 9 trees of page 7: >= 1 read 26/30 right, none 0/15.

2026-12-19 later (user: 「左邊改上星期的hp分群+read_pair排樹，並都統一，是以完整演化樹拓樸全對數量來看」): whole-tree topology, same tree step in both
arms (haploclone, read pairs, weight 100), only the clustering differs: 30 29 28 30 27 vs 39 39 37 39 36 (summary_tree.txt, score_tree.py); trees 20:2 p 0.00012.
"""
import slidekit
from slidekit import S, page, write_page

W, H = 1200, 550
s = S("pair-cluster", W, H + 48)


def half(x, y, r, left, right, sw=2.5):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


# ---------------- one bar chart, same layout as pairs-result (right panel removed, user comment 2026-12-19) ----------------
s.rect(0, 0, W, H, "panel", r=14)
X0, X1, Y0, YT = 130, 1130, 440, 90          # axis origin, right end, top of axis (= 50 trees)
sc = (Y0 - YT) / 50
s.text(60, 50, "整棵樹的拓樸全對（棵，共 50）", "h", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, X1, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, X1, Y0, "ink2", 2.5)
for i, (runs, col, lab, tc) in enumerate((((30, 29, 28, 30, 27), "hp1l", ("上星期", "HP 分群＋read_pair 排樹"), "ink2"), ((39, 39, 37, 39, 36), "hp1", ("這星期", "聯合分群＋read_pair 排樹"), "hp1"))):
    v = sum(runs) / 5                        # bar = mean of the 5 runs, label = range
    cx = X0 + 280 + i * 440
    s.rect(cx - 95, Y0 - v * sc, 190, v * sc, col, r=4)
    s.text(cx, Y0 - v * sc + 42, f"{min(runs)}–{max(runs)}", "big", "middle", "ink" if i == 0 else "on")
    s.text(cx, Y0 + 36, lab[0], "h", "middle", tc)
    s.text(cx, Y0 + 70, lab[1], "h", "middle", tc)
s.text(W / 2, H + 36, "同第 7 頁 50 棵：3 個 clone、1000 個 SNV、purity 1.0、40×；讀長 20 kb、每 Mb 5 個 SNV；沒有讀錯；read 模擬 5 次，長條是平均",
       "s", "middle", "ink2")

NOTES = ("這頁是這星期的結果，直接看整棵演化樹的拓樸對了幾棵：群數要一樣，樹的形狀也要一模一樣。"
         "同樣 50 棵樹，沒有讀錯，read 重新模擬 5 次。兩邊排樹的方法完全一樣，都用讀數配對，唯一的差別是分群。"
         "左邊是上星期的做法，只用 HP 分群，27 到 30 棵；右邊換成 HP 和讀數配對的聯合分群，36 到 39 棵。"
         "以樹來算，20 棵變好、2 棵變差，p 值 0.0001。"
         "主要進步在分支的樹：5 次合計，分支樹從 115 次對 57 次增加到 88 次。"
         "左邊和第 7 頁右邊那條是同一個結果。"
         "還沒對的，大多是兩群還是併在一起，或是兄弟被排成父子。")

write_page("pair-cluster", page("pair-cluster", "讀數配對：加入分群", s, notes=NOTES))
