"""12-16 deck page joint-result (user 2026-12-20: 「再插入一頁展示聯合分群和排樹的數據統計圖」). Same layout as pair-cluster, whole-tree topology, 50 trees, 5 runs.
Source lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/summary_arms.txt: lastweek 30 29 28 30 27; joint 39 39 37 39 36; joint_hp1 39 43 39 42 39.
Joint vs last week 20:2 p 0.00012 (summary_tree.txt); joint ordering vs joint clustering only 9:4 p 0.27, setting found on these same trees, so the footnote says not validated yet.
"""
# 2026-12-20: shown for a short time with 50 fresh trees (28-33, 40-42, 40-46; commit "page 11 with the 50 fresh trees"), then back to the trees of page 8
# (user: 「先幫我復原舊數據，不然也無法看出到底改進哪些類別」) so pages 8, 9, 11, 12 use the same 50 trees. Fresh-tree result stays in the notes.
from slidekit import S, page, write_page

W, H = 1200, 550
s = S("joint-result", W, H + 48)
s.rect(0, 0, W, H, "panel", r=14)
X0, X1, Y0, YT = 130, 1160, 440, 90
sc = (Y0 - YT) / 50
s.text(60, 50, "整棵樹的拓樸全對（棵，共 50）", "h", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, X1, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, X1, Y0, "ink2", 2.5)
BARS = (((30, 29, 28, 30, 27), "hp1l", "ink", "HP 分群", "read_pair 排樹", "ink2"),
        ((39, 39, 37, 39, 36), "hp1", "on", "聯合分群", "read_pair 排樹", "ink2"),
        ((39, 43, 39, 42, 39), "c4", "on", "聯合分群", "聯合排樹", "c4"))
for i, (runs, col, inside, l1, l2, tc) in enumerate(BARS):
    m = sum(runs) / 5
    cx = X0 + 175 + i * 340
    s.rect(cx - 90, Y0 - m * sc, 180, m * sc, col, r=4)
    for k, v in enumerate(runs):             # the 5 runs
        s.circle(cx - 56 + k * 28, Y0 - v * sc, 6.5, "on", "ink", 2.5)
    s.text(cx, Y0 - 110, f"{min(runs)}–{max(runs)}", "big", "middle", inside)
    s.text(cx, Y0 + 36, l1, "h", "middle", tc)
    s.text(cx, Y0 + 70, l2, "h", "middle", tc)
s.text(W / 2, H + 36, "同第 10 頁的 50 棵和模擬條件；圓點是 5 次模擬，長條是平均", "s", "middle", "ink2")

NOTES = ("這頁看整棵演化樹的拓樸對了幾棵，和第 10 頁同樣 50 棵樹、同樣 5 次模擬，前兩根就是第 10 頁的兩根。"
         "第一根是上星期的做法，27 到 30 棵。第二根把分群換成聯合分群，36 到 39 棵：20 棵變好、2 棵變差，p 值 0.0001，這一步確定有效。"
         "第三根連排樹也換成聯合排樹，39 到 43 棵：和第二根比，9 棵變好、4 棵變差，p 值 0.27，看起來更好，但還不能確定。"
         "進步主要來自把讀數配對的權重從 100 降到 1，只降權重、不加 HP 就有 39 到 40 棵。"
         "而且這個設定是看過這 50 棵的結果才想到的，所以另外用 50 棵全新的樹驗證：三種做法是 28 到 33、40 到 42、40 到 46 棵。聯合分群確認有效，23 棵變好、3 棵變差，p 值 0.00009；聯合排樹 8 棵變好、2 棵變差，p 值 0.11，還是沒有確認。"
         "第 11 頁剩下的 11 棵裡，貼近主幹的 3 棵（第 1、20、29 棵）改成聯合排樹後分別對 5、5、4 次，解決了；另外 8 棵還沒解決。"
         "退步最多的是第 11 棵樹，從 5 次變 3 次。")

write_page("joint-result", page("joint-result", "聯合分群＋聯合排樹：重建結果", s, notes=NOTES))
