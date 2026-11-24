"""Page 11 (tree-types): tree shapes produced by the fixed parameters at 40x, seeds 1-20.

Data (2026-11-21 runs for the HCC1395 comparison, 40x):
  /tmp/claude-1024/-bip8-disk-boyu114-main-work/49121422-01a5-403b-87c6-efcebf1ef08a/scratchpad/hcc/sim40/in{1..20}/truth_tree.tsv
  diplosim --n-clones 3 --n-snv 1000 --coverage 40 --min/max-tumour-purity 1 --seed 1..20, one run per seed.
  All 20 truth_tree.tsv are byte-identical to the 60x runs in /bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work/in*/
  (checked 2026-11-22): depth does not change the tree.
  linear (normal -> 1 -> 2 -> 3): seeds 1 2 3 4 10 11 13 14 15 16 17 20 (12)
  branch (normal -> 1 -> {2, 3}): seeds 5 6 7 8 9 12 18 19 (8)
  trunk: 500 SNVs, CCF 1.0 in every tree.
  Ranges over the trees of each shape (2026-11-22; branch: clone 2 = the child with the higher CCF, as on page 9):
    linear clone 2 CCF 0.37-0.98, 28-429 SNVs; clone 3 CCF 0.02-0.82, 71-472 SNVs
    branch clone 2 CCF 0.19-0.80, 1-480 SNVs;  clone 3 CCF 0.04-0.43, 20-499 SNVs
Sketch approved by the user 2026-11-22 (BRIEF.md "第 11 頁 tree-types"); "only compared, not reconstructed" goes in the notes only.
"""
from slidekit import S, page, write_page, tag

W, H = 1200, 540
s = S("tree-types", W, H)
COL = {1: "c1", 2: "c2", 3: "c3"}
LINEAR = [1, 2, 3, 4, 10, 11, 13, 14, 15, 16, 17, 20]
BRANCH = [5, 6, 7, 8, 9, 12, 18, 19]
PW, PH = 588, 440


def node(p, c, label, side="start"):
    s.circle(*p, 22, COL[c], "cellline", 1.5)
    dx = 32 if side == "start" else -32
    s.text(p[0] + dx, p[1] + 8, label, "t", side, COL[c])


def normal(p):
    s.circle(*p, 14, "normal", "cellline", 1.5)
    s.text(p[0] + 24, p[1] + 7, "正常細胞", "s", "start", "ink2")


def seeds(x0, y0, lst, col):
    s.text(x0, y0, "seed", "s", "start", "ink2")
    for k, sd in enumerate(lst):
        x = x0 + 56 + (k % 8) * 54
        y = y0 - 22 + (k // 8) * 40
        s.rect(x, y, 46, 30, "on", col, r=6, sw=2)
        s.text(x + 23, y + 22, str(sd), "s", "middle", "ink")


def trunk_label(a, b):
    s.star((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, 10)
    s.text(a[0] + 22, (a[1] + b[1]) / 2 + 6, "500 個 SNV", "s", "start", "mut")


# ① linear ------------------------------------------------------------------------------------------------
s.rect(0, 0, PW, PH, "panel", r=12)
s.text(24, 40, "① 直線樹", "h", "start", "ink")
s.text(140, 40, "12／20 棵", "h", "start", "mut")
tag(s, PW - 140, 34, "模擬真值樹", "real")
cx = 150
pts = [(cx, 76), (cx, 150), (cx, 220), (cx, 290)]
for a, b in zip(pts, pts[1:]):
    s.line(*a, *b, "line2", 4)
normal(pts[0])
trunk_label(pts[0], pts[1])
LRANGE = {2: ("CCF 0.37–0.98", "28–429 個 SNV"), 3: ("CCF 0.02–0.82", "71–472 個 SNV")}
for i, c in enumerate((1, 2, 3)):
    if c > 1:
        ym = (pts[i][1] + pts[i + 1][1]) / 2
        s.star(cx, ym, 10)
    node(pts[i + 1], c, "clone 1  CCF 1.0" if c == 1 else f"clone {c}  {LRANGE[c][0]}")
seeds(24, 362, LINEAR, "c4")

# ② branching ---------------------------------------------------------------------------------------------
BX = W - PW
s.rect(BX, 0, PW, PH, "panel", r=12)
s.text(BX + 24, 40, "② 分支樹", "h", "start", "ink")
s.text(BX + 140, 40, "8／20 棵", "h", "start", "mut")
tag(s, W - 140, 34, "模擬真值樹", "real")
bx = BX + 240
r0, n1, n2, n3 = (bx, 76), (bx, 150), (bx - 120, 238), (bx + 120, 238)
for a, b in [(r0, n1), (n1, n2), (n1, n3)]:
    s.line(*a, *b, "line2", 4)
normal(r0)
trunk_label(r0, n1)
node(n1, 1, "clone 1  CCF 1.0")
BRANGE = {2: ("CCF 0.19–0.80", "1–480 個 SNV"), 3: ("CCF 0.04–0.43", "20–499 個 SNV")}
for p, c in [(n2, 2), (n3, 3)]:
    mx, my = (n1[0] + p[0]) / 2, (n1[1] + p[1]) / 2
    s.star(mx, my, 10)
    s.circle(*p, 22, COL[c], "cellline", 1.5)
    s.text(p[0], p[1] + 46, f"clone {c}", "t", "middle", COL[c])
    s.text(p[0], p[1] + 72, BRANGE[c][0], "s", "middle", COL[c])
seeds(BX + 24, 362, BRANCH, "c4")

# settings strip ------------------------------------------------------------------------------------------
Y = PH + 14
s.rect(0, Y, W, H - Y, "hl", r=12)
s.text(24, Y + 34, "設定：3 群・1,000 個 SNV・深度 40×・purity 1.0　｜　seed 1–20，每個 seed 跑 1 次＝20 棵", "t", "start", "ink")
s.text(24, Y + 68, "CCF 範圍＝同一種樹形各棵的最小–最大；分支樹的 clone 2 是 CCF 較高的那支。樹形、CCF、SNV 數由 seed 隨機決定", "s", "start", "ink2")

TITLE = "固定參數 40×、seed 1–20：12 棵直線樹、8 棵分支樹"
NOTES = ("這頁要看的是：用目前的固定參數，3 個腫瘤 clone、1,000 個 SNV、深度 40×、purity 1.0，"
         "從 seed 1 到 20 各跑一次，總共 20 棵樹，只會出現兩種樹形。"
         "左邊是直線樹，正常細胞變成 clone 1，clone 1 再變成 clone 2，clone 2 再變成 clone 3，有 12 棵；"
         "右邊是分支樹，clone 1 分出 clone 2 和 clone 3，有 8 棵。下面的小方格是每種樹形對應的 seed 號碼。"
         "每棵樹的主幹都是 500 個 SNV、CCF 1.0，另外 500 個 SNV 分給 clone 2 和 clone 3。圖上 clone 2、3 旁邊的 CCF 是同一種樹形各棵的最小到最大：直線樹 clone 2 的 CCF 0.37 到 0.98，clone 3 的 CCF 0.02 到 0.82；分支樹把 CCF 較高的那支叫 clone 2，CCF 0.19 到 0.80，clone 3 的 CCF 0.04 到 0.43。範圍很寬，表示同樣的參數會產生差很多的樹；樹形、CCF 和 SNV 數都由 seed 隨機決定，所以參數固定也會長出不同的樹。右上角標的是模擬真值樹，不是重建結果。"
         "補充：這批 40× 模擬是 11 月 21 日為了和 HCC1395 比統計量跑的，沒有拿去做重建；"
         "它們的真值樹和 11 月 20 日 60× 那批完全相同，因為深度只影響 read 數，不影響樹。")

write_page("tree-types", page("tree-types", TITLE, s, notes=NOTES))
