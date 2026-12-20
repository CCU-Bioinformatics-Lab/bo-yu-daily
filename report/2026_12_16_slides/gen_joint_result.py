"""12-16 deck page joint-result (user 2026-12-20: 「再插入一頁展示聯合分群和排樹的數據統計圖」). Same layout as pair-cluster, whole-tree topology, 50 trees, 5 runs.
Source lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/summary_arms.txt: lastweek 30 29 28 30 27; joint 39 39 37 39 36; joint_hp1 39 43 39 42 39.
Joint vs last week 20:2 p 0.00012 (summary_tree.txt); joint ordering vs joint clustering only 9:4 p 0.27, setting found on these same trees, so the footnote says not validated yet.
"""
# 2026-12-20 (user: 「更新第 11 頁，更新成新 50 棵的結果」): bars now from lab_report 2026-12-20_joint_fresh50/summary.txt, arms A B C, 50 fresh trees (seeds 31001+),
# rules fixed before the run. B vs A 23:3 p 0.000088; C vs B 8:2 p 0.11; C vs A 28:0. Old values (same trees as page 8): 27-30, 36-39, 39-43.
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
BARS = (((29, 28, 31, 33, 31), "hp1l", "ink", "HP 分群", "read_pair 排樹", "ink2"),
        ((40, 40, 42, 41, 40), "hp1", "on", "聯合分群", "read_pair 排樹", "ink2"),
        ((46, 43, 43, 40, 42), "c4", "on", "聯合分群", "聯合排樹", "c4"))
for i, (runs, col, inside, l1, l2, tc) in enumerate(BARS):
    m = sum(runs) / 5
    cx = X0 + 175 + i * 340
    s.rect(cx - 90, Y0 - m * sc, 180, m * sc, col, r=4)
    for k, v in enumerate(runs):             # the 5 runs
        s.circle(cx - 56 + k * 28, Y0 - v * sc, 6.5, "on", "ink", 2.5)
    s.text(cx, Y0 - 110, f"{min(runs)}–{max(runs)}", "big", "middle", inside)
    s.text(cx, Y0 + 36, l1, "h", "middle", tc)
    s.text(cx, Y0 + 70, l2, "h", "middle", tc)
s.text(W / 2, H + 36, "新的 50 棵樹，模擬條件同第 8 頁；圓點是 5 次模擬，長條是平均", "s", "middle", "ink2")

NOTES = ("這頁是驗證：換 50 棵全新的樹，參數和第 8 頁一樣，方法和判定標準在跑之前就固定，只跑一次。因為樹不同，數字和第 8 頁不會一樣。"
         "看整棵演化樹的拓樸對了幾棵，每棵樹模擬 5 次。"
         "第一根是上星期的做法，28 到 33 棵。第二根把分群換成聯合分群，40 到 42 棵：23 棵變好、3 棵變差，p 值 0.00009，確認有效。"
         "第三根連排樹也換成聯合排樹，40 到 46 棵：和第二根比，8 棵變好、2 棵變差，p 值 0.11，看起來更好，但還沒有確認。進步都在直線的樹，分支的樹沒變。"
         "聯合排樹的進步多半來自把讀數配對的權重從 100 降到 1：只降權重、不加 HP 是 41 到 43 棵，和第三根分不出差別。"
         "兩步都換，和上星期比是 28 棵變好、沒有一棵變差。"
         "新的樹還剩 7 棵沒解決，4 棵是 CCF 太接近，3 棵是兄弟變父子，和第 12 頁的兩類相同。模擬沒有加讀錯。")

write_page("joint-result", page("joint-result", "聯合分群＋聯合排樹：重建結果", s, notes=NOTES))
