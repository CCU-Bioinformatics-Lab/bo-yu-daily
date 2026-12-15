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


# ---------------- left: table (2 columns, user 2026-12-15: 「刪掉中間兩欄」) ----------------
LW = 560
s.rect(0, 0, LW, H, "panel", r=14)
s.text(30, 44, "群數對（排樹前）", "b", "start", "ink")
s.text(30, 70, "棵（共 50）", "s", "start", "mute")
# two bars, 41 / 41 of 50 (user comment 2026-12-15: 統計數據只留下群數對)
BASE, TOP = 450, 110                      # y of 0 and of 50 trees
s.line(60, BASE, LW - 40, BASE, "line2", 2)
s.line(60, TOP, LW - 40, TOP, "line", 1.2, dash=True)
s.text(LW - 40, TOP - 8, "50", "s", "end", "mute")
for x, v, col, lab, sub in ((180, 41, "unphased", "只用 HP", None), (390, 41, "hp1", "HP＋讀數配對", "（錨定修正）")):
    hh = (BASE - TOP) * v / 50
    s.rect(x - 60, BASE - hh, 120, hh, col, r=6)
    s.text(x, BASE - hh - 14, str(v), "big", "middle", "ink")
    s.text(x, BASE + 34, lab, "s", "middle", "ink" if sub is None else "hp1")
    if sub:
        s.text(x, BASE + 60, sub, "s", "middle", "hp1")

# ---------------- right: why it does not help (one picture: SNVs far apart, a read rarely covers two) ----------------
X, RW = 590, 610
s.rect(X, 0, RW, H, "panel", r=14)
s.text(X + 24, 44, "為什麼沒用：SNV 離太遠，配對太少", "b", "start", "ink")
HY, HX0, HX1 = 150, X + 60, X + RW - 30
s.text(HX0 - 12, HY + 6, "HP1", "b", "end", "hp1")
s.bar(HX0, HY - 7, HX1 - HX0, "hp1", 14)
SN = [HX0 + 30, HX0 + 165, HX0 + 300, HX0 + 335, HX0 + 480]     # x of SNVs; 3rd and 4th close together
for x in SN:
    s.star(x, HY - 24, 10)
# distance between two lone SNVs
s.arrow(SN[0], HY - 56, SN[1], HY - 56, None, "ink2", 2, head=7)
s.arrow(SN[1], HY - 56, SN[0], HY - 56, None, "ink2", 2, head=7)
s.text((SN[0] + SN[1]) / 2, HY - 66, "相隔約 400 kb", "s", "middle", "ink2")
# reads (20 kb) under each SNV
RL, RY0 = 60, HY + 40
for x in (SN[0], SN[1], SN[4]):
    s.line(x - RL / 2, RY0, x + RL / 2, RY0, "ink", 4)
    s.circle(x, RY0, 6.5, "mut")
mx = (SN[2] + SN[3]) / 2
s.line(mx - RL / 2 - 6, RY0, mx + RL / 2 + 6, RY0, "ink", 4)
s.circle(SN[2], RY0, 6.5, "mut"); s.circle(SN[3], RY0, 6.5, "mut")
s.text(SN[1], RY0 + 34, "read 20 kb", "s", "middle", "mute")
# verdicts
for x in (SN[0], SN[1], SN[4]):
    s.xmark(x, RY0 + 72, 9, "mute", 3.5)
s.path(f"M{mx - 11},{RY0 + 72} L{mx - 3},{RY0 + 81} L{mx + 13},{RY0 + 61}", "stok", 4)
s.text(HX0 - 12, RY0 + 79, "配對", "s", "end", "ink2")

s.line(X + 20, 340, X + RW - 20, 340, "line", 1.2)
s.text(X + RW / 2, 410, "只有約 9% 的 SNV 有配對", "big", "middle", "mut")
s.text(X + RW / 2, 452, "（每棵 1000 個中約 93 個）", "s", "middle", "mute")
s.text(X + RW / 2, 498, "其他 91% 分群時只能靠 HP → 結果和只用 HP 一樣", "s", "middle", "ink2")

s.text(W / 2, H + 36, "同第 10 頁 50 棵：3 個 clone、1000 個 SNV、purity 1.0、40×；讀長 20 kb、每 Mb 5 個 SNV；排樹都用讀數配對",
       "s", "middle", "ink2")

NOTES = ("這頁把讀數配對放進分群，也就是排樹之前。同樣是第 10 頁那 50 棵樹、同樣參數。"
         "左邊兩欄：只用 HP 分群，和 HP 加讀數配對（錨定修正：群中心固定，只讓有配對的 SNV 依配對換群）。"
         "投影片只放群數對：兩者都是 41 棵（共 50）。其他指標也相同：分群一對一都是 33 棵，兩群被併成一群都是 9 棵，SNV 分到對的群約 94.5%，整棵樹全對都是 26 棵，逐棵也相同。"
         "右邊是原因：每 Mb 5 個 SNV，分到同一條 HP 上平均相隔約 400 kb，而 read 只有 20 kb，"
         "所以一條 read 幾乎只蓋到一個 SNV，只有約 9% 的 SNV 有配對；其他 91% 分群時只能靠 HP。"
         "補充：沒有錨定的修正會重算群中心，連沒有配對的 SNV 也被搬動，反而弄壞 3 棵（一對一 30 棵、全對 23 棵）。"
         "讀長 100 kb、每 Mb 25 個 SNV 時，九成 SNV 有配對，加配對分群讓整棵全對從 30 棵變 35 到 36 棵。")

write_page("pair-cluster", page("pair-cluster", "讀數配對：加入分群", s, notes=NOTES))
