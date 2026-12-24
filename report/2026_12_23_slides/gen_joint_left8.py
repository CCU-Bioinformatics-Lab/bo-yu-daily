"""12-23 deck page joint-left8 (user 2026-12-20: 「插入11頁畫聯合分群＋聯合排樹後還沒解決的 8 棵類別」), right after joint-result.
Same drawing as joint-left, without 貼近主幹 (solved by joint ordering: trees 1 20 29 = 5 5 4 of 5).
Source lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads: summary_arms.txt arm joint_hp1 (wrong in >= 3 of 5 runs: 10 24 28 5 9 22 36 77), why_joint.txt
(clusters, 01 reads). CCF 太接近 10 24 28 right 2 0 0 of 5, all 13 wrong runs have only 2 clusters; 兄弟變父子 5 9 22 36 77 right 1 0 1 1 1, no 01 read in all 21 wrong runs.
"""
import re

from slidekit import S, page, write_page, icons

CLOSE, SIB = {10, 24, 28}, {5, 9, 22, 36, 77}
SRC = "../../lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/summary_arms.txt"
left = re.search(r"^joint_hp1 .*\n.*wrong >=3: \[(.*)\]", open(SRC).read(), re.M)[1]
assert CLOSE | SIB == {int(x) for x in left.split(",")}

W, H, PW, PG = 1200, 540, 588, 24
s = S("joint-left8", W, H)
R, GX = 24, 98
T1, T2, T3 = 156, 272, 366


N = "normal"
PANELS = [("CCF 太接近", CLOSE, [None, "c1", ("c2", "c3")], [N, "c1", ("c2", "c3")], R),
          ("兄弟變父子", SIB, [None, "c1", "c2", "c3"], [N, "c1", "c2", "c3"], 16)]
for i, (title, trees, groups, got, r3) in enumerate(PANELS):
    x0 = i * (PW + PG); cx = x0 + PW / 2; tx = x0 + 176
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(cx, 46, title, "big", "middle", "ink")
    for y, lab in ((T1, "真值"), (T2, "聯合分群"), (T3, "聯合排樹")):
        s.text(x0 + 70, y + 8, lab, "b", "middle", "ink2")
    ax = x0 + 70
    s.arrow(ax, T1 + 24, ax, T2 - 22, None, "ink2", 3.5, head=11); s.arrow(ax, T2 + 20, ax, T3 - 20, None, "ink2", 3.5, head=11)
    if i == 0:
        icons.chain(s, tx, T1, [N, "c1", "c2", "c3"], R, GX)
        for k, v, c in ((2, "0.94", "c2"), (3, "0.92", "c3d")):
            s.text(tx + k * GX, T1 + 50, v, "b", "middle", c)
    else:
        icons.branch(s, tx, T1, R, GX, 34, r3=r3)
        s.text(tx + 2 * GX + 36, T1 - 27, "0.60", "b", "start", "c2"); s.text(tx + 2 * GX + 36, T1 + 41, "0.19", "b", "start", "c3d")
    icons.chain(s, tx, T2, groups, R, GX, r3=r3, grow=1, lines=False); icons.chain(s, tx, T3, got, R, GX, r3=r3, grow=1)
    s.xmark(tx + 3 * GX + (0 if i == 0 else 56), T2 if i == 0 else T3, 13, "mut", 7)
    if i == 0:                                         # two groups of SNVs whose CCF piles mix completely
        icons.dot_pile(s, cx, 470, ["3", "2", "32", "233", "3232", "2323", "3223", "2322", "232", "23", "2", "2"])
        icons.dot_key(s, cx + 112, 432)
        s.line(cx - 150, 470, cx + 150, 470, "ink2", 2.5); s.text(cx + 162, 477, "CCF", "s", "start", "ink2")
        s.text(cx, 518, "CCF 只差 0.02–0.08", "big", "middle", "ink")
    else:                                              # the read that would tell siblings apart: small clone's SNV only (01)
        a, b, y = cx - 60, cx + 60, 462
        for sx, c in ((a, "c2"), (b, "c3")):
            s.circle(sx, y - 28, 10, c, "on", 1.5)
        icons.read(s, a - 65, b + 65, y, [(a, False), (b, True)], sw=6, r=10)
        s.text(b + 84, y + 7, "01", "n", "start", "ink2")
        s.text(cx, 518, "這種 read 一條都沒有", "big", "middle", "ink")

NOTES = (
    "這頁是聯合分群加聯合排樹之後，同樣 50 棵樹裡還沒解決的 8 棵，標準是 5 次模擬至少錯 3 次。第 11 頁的 11 棵裡，貼近主幹的 3 棵已經解決，所以這頁沒有。"
    "每一格從上到下是真值、聯合分群、聯合排樹，紅色叉叉是出錯的那一步。"
    "左邊 3 棵是 CCF 太接近，是第 10、24、28 棵，只差 0.02 到 0.08。錯的 13 次都是分群只分出兩群，後面怎麼排樹都救不回來。圖上是第 24 棵。下面一點是一個 SNV，疊得越高代表 SNV 越多；紫色和黃色混在同一堆，所以看不出是兩群。點圖是示意，點數不是實際個數。"
    "右邊 5 棵是兄弟變父子，是第 5、9、22、36、77 棵。群數對了，是排樹錯。要證明是兄弟，要有只帶小群突變的 read，也就是 01；錯的 21 次，兩群之間一條 01 都沒有。圖上是第 77 棵。"
    "5 次裡對的次數：第 10 棵 2 次，第 24、28、9 棵 0 次，第 5、22、36、77 棵各 1 次。"
)

write_page("joint-left8", page("joint-left8", "聯合分群＋聯合排樹後還沒解決的 8 棵", s, notes=NOTES))
