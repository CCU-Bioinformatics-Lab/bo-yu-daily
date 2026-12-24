"""12-23 deck page 7 (hp-gaps): the 32 trees HP still gets wrong, in page 9's outcome types (user 2026-12-15:
「第七頁 hp 分不好的樹更新成第九頁的」), and which feature could help.

Numbers only from lab_report/haploclone_reconstruction/2026-12-15_pairs_only/ (summary_p9.txt; score_p9.py, arm fhp =
HP pre-clustering + tree from HP, seed 1): 32 of 50 wrong = siblings drawn as parent-child 13 + parent-child drawn as
siblings 2 + clustering wrong 17 (clusters merged 9, SNVs misassigned 8). Read pairs later fix 7 of 13, 2 of 2, 0 of 17.
Examples (true CCFs from feature_eval_20261212_data/pairs/s*/in/truth_tree.tsv): s18 siblings 0.64 + 0.18 (rebuilt as a chain),
s16 parent 0.37 -> child 0.14 (rebuilt as siblings), s24 parent 0.94 -> child 0.92 (merged).
Earlier version (cause categories: siblings 10/11, close CCF 4, tiny clone 14, other 3) superseded.
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 545
s = S("hp-gaps", W, H)


# ---- header ----
s.text(20, 34, "給 HP 仍分不好：32 棵（共 50）", "h", "start", "ink")
s.text(298, 76, "真值", "b", "middle", "ink2")
s.text(676, 76, "重建", "b", "middle", "ink2")
# legend for the read glyph (alt / ref)
icons.read_dot(s, 1010, 28, True, 6); s.text(1024, 35, "alt", "b", "start", "ink")
icons.read_dot(s, 1092, 28, False, 6); s.text(1106, 35, "ref", "b", "start", "ink")

ROW_Y0, ROW_H, ROW_GAP = 92, 124, 14
FX = 900          # fix column start
rows = []
for i in range(3):
    y0 = ROW_Y0 + i * (ROW_H + ROW_GAP)
    rows.append((y0, y0 + ROW_H / 2))
    s.rect(0, y0, W, ROW_H, "panel", r=14)

# Row labels (column 1) and counts
LABELS = [("兄弟被排成父子", "13 棵"), ("父子被排成兄弟", "2 棵"), ("分群錯", "17 棵")]
for (y0, cy), (lab, n) in zip(rows, LABELS):
    s.text(24, cy - 6, lab, "h", "start", "ink")
    s.text(24, cy + 34, n, "big", "start", "mut")

# ---- row 1: branching -> linear chain (siblings stacked), s18 ----
y0, cy = rows[0]
(c2x, c2y), (c3x, c3y) = icons.branch(s, 250, cy, r=15, gap=48, dy=34)[2:]
s.text(c2x + 22, c2y + 7, "0.64", "s", "start", "mut")
s.text(c3x + 22, c3y + 7, "0.18", "s", "start", "mut")
s.arrow(410, cy, 588, cy, None, "ink2", 2.5)
pts = icons.chain(s, 610, cy, ["normal", "c1", "c2", "c3"], r=15, gap=44)
s.text(pts[2][0], cy + 38, "0.64", "s", "middle", "mut")
s.text(pts[3][0], cy + 38, "0.18", "s", "middle", "mut")

# ---- row 2: linear -> branching (parent-child drawn as siblings), s16 ----
y0, cy = rows[1]
pts = icons.chain(s, 230, cy, ["normal", "c1", "c2", "c3"], r=15, gap=48)
s.text(pts[2][0] - 4, cy + 38, "0.37", "s", "middle", "mut")
s.text(pts[3][0] + 6, cy + 38, "0.14", "s", "middle", "mut")
s.arrow(392, cy, 588, cy, None, "ink2", 2.5)
(c2x, c2y), (c3x, c3y) = icons.branch(s, 610, cy, r=15, gap=48, dy=34)[2:]
s.text(c2x + 22, c2y + 7, "0.37", "s", "start", "mut")
s.text(c3x + 22, c3y + 7, "0.14", "s", "start", "mut")

# ---- row 3: clustering wrong (two clones merged), s24 ----
y0, cy = rows[2]
pts = icons.chain(s, 238, cy + 6, ["normal", "c1", "c2", "c3"], r=15, gap=40)
(c2x, c2y), (c3x, c3y) = pts[2], pts[3]
s.path(f"M{c2x},{c2y - 17} Q{(c2x + c3x) / 2},{c2y - 42} {c3x},{c3y - 17}", "mut", 2.5, dash=True)
s.text((c2x + c3x) / 2, c2y - 40, "差 0.02", "s", "middle", "mut")
s.text(c2x - 4, c2y + 38, "0.94", "s", "middle", "mut")
s.text(c3x + 6, c3y + 38, "0.92", "s", "middle", "mut")
s.arrow(392, cy + 6, 588, cy + 6, None, "ink2", 2.5)
icons.chain(s, 610, cy + 6, ["normal", "c1", ("c2", "c3")], r=15, gap=44)

# ---- fix column ----
for i, (y0, cy) in enumerate(rows):
    s.arrow(772, cy, FX - 16, cy, None, "line2" if i == 2 else "hp1", 3, head=10)
# row 1: ② read pairs, siblings never give 11
y0, cy = rows[0]
icons.badge(s, FX + 20, cy - 22, 2, small=True)
s.text(FX + 46, cy - 14, "讀數配對", "h", "start", "hp1")
s.text(FX + 6, cy + 34, "兄弟 clone 沒有", "b", "start", "ink")  # user comment 2026-12-12
icons.read_pair(s, FX + 172, cy + 27, "11", r=6, gap=22, pad=11)
s.text(FX + 220, cy + 34, "11", "n", "start", "ink")
# row 2: ② read pairs, parent and child alt on one read
y0, cy = rows[1]
icons.badge(s, FX + 20, cy - 22, 2, small=True)
s.text(FX + 46, cy - 14, "讀數配對", "h", "start", "hp1")
icons.read_pair(s, FX + 18, cy + 27, "11", r=6, gap=22, pad=11)
s.text(FX + 66, cy + 34, "有 11 → 上下", "b", "start", "ink")
# row 3: clustering is shared, no tree feature helps
y0, cy = rows[2]
s.text(FX + 6, cy - 6, "更深定序", "h", "start", "mute")
s.text(FX + 6, cy + 28, "更多 SNV", "h", "start", "mute")

# ---- bottom ----
YB = ROW_Y0 + 3 * ROW_H + 2 * ROW_GAP
s.text(W - 10, YB + 36, "15 棵：② 讀數配對可能幫上忙", "b", "end", "hp1")

NOTES = ("給 HP 之後，50 棵裡還有 32 棵分不好，這頁看錯成什麼樣子。"
         "第一種 13 棵：真值是分支樹，兩個兄弟 subclone 被排成上下，變成一條直線，例如 CCF 0.64 和 0.18 的兄弟。"
         "第二種 2 棵：反過來，真值是直線，親代 0.37、子代 0.14，被排成兄弟。"
         "這兩種是樹形問題，分群已經對了，下一個特徵讀數配對可以處理：兄弟 clone 之間不會有 11 的 read，上下就會有。"
         "第三種 17 棵是分群就錯了：兩個 clone 被併成一群，或 SNV 分錯群，例如親代 0.94、子代 0.92 只差 0.02。"
         "分群錯的話，排樹用什麼都救不回來，要更深定序或更多 SNV。所以讀數配對可能幫上忙的是 15 棵。")

write_page("hp-gaps", page("hp-gaps", "HP 分相：還沒解決的樹", s, notes=NOTES))
