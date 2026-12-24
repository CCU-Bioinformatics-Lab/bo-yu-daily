"""12-23 deck page hp-merged (page 6): the trees last week's method gets wrong, by category (user 2026-12-19: title 「HP 分群＋讀數配對排樹分不好的樹」,
「幫我分析類別，並重新設計該頁，一樣以示意圖為主，不要用過多文字」). Replaces the HP-only 9-tree version (live_backup/2026-12-19).

Source: lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/{why_lastweek.txt,sib_reads.txt}: 50 trees, reads simulated 5 times, no read errors,
whole-tree topology; listed = wrong in >= 3 of 5 runs (21 trees). Category = most common wrong result, merged trees split by the CCF gap of the merged pair.
  CCF 太接近  10 trees, gap 0.02-0.09, drawn 24 | 小 clone、SNV 太少  4 trees, 17-37 SNVs, gap 0.11-0.20, drawn 34
  兄弟變父子   7 trees; in 28 of their 29 wrong runs no "01" read (small clone only) links the two reconstructed clusters, drawn 77.
"""
import re

from slidekit import S, page, write_page, icons

CLOSE, SMALL, SIB = {1, 4, 10, 20, 24, 28, 29, 39, 12, 42}, {25, 30, 34, 60}, {5, 9, 19, 22, 36, 71, 77}
SRC = "../../lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/why_lastweek.txt"
listed = {int(x) for x in re.findall(r"^(\d+) (?:line|branch) \[", open(SRC).read(), re.M)}
assert CLOSE | SMALL | SIB == listed and len(listed) == 21 == len(CLOSE) + len(SMALL) + len(SIB)

W, H, PW, PG = 1200, 496, 384, 24
s = S("hp-merged", W, H)
R, GX = 22, 78


def tree(x, y, kind, r3):
    """Returns the node centres, normal first."""
    if kind == "branch":
        return icons.branch(s, x, y, R, GX, 36, r3=r3)
    return icons.chain(s, x, y, ["normal", "c1", "c2", "c3"] if kind == "chain" else ["normal", "c1", ("c2", "c3")], R, GX, r3=r3, grow=2)


T1, T2 = 168, 318
PANELS = [("CCF 太接近", CLOSE, "chain", "merged", R, ("0.94", "0.92")),
          ("小 clone、SNV 太少", SMALL, "branch", "merged", 14, ("0.31", "0.19")),
          ("兄弟變父子", SIB, "branch", "chain", 14, ("0.60", "0.19"))]
for i, (title, trees, true, got, r3, (la, lb)) in enumerate(PANELS):
    x0 = i * (PW + PG); cx = x0 + PW / 2; tx = x0 + 96
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(cx, 48, title, "big", "middle", "ink")
    s.text(x0 + 20, T1 + 8, "真值", "b", "start", "ink2"); s.text(x0 + 20, T2 + 8, "重建", "b", "start", "ink2")
    n = tree(tx, T1, true, r3)
    if true == "chain":
        s.text(n[2][0], T1 + 50, la, "b", "middle", "c2"); s.text(n[3][0], T1 + 50, lb, "b", "middle", "c3d")
    else:
        s.text(n[2][0] + 32, n[2][1] + 7, la, "b", "start", "c2"); s.text(n[3][0] + 32, n[3][1] + 7, lb, "b", "start", "c3d")
    s.arrow(tx + GX, T1 + 62, tx + GX, T2 - 40, None, "ink2", 4, head=13)
    tree(tx, T2, got, r3)
    if i == 0:
        s.text(cx, 440, "CCF 只差 0.02–0.09", "big", "middle", "ink")
    elif i == 1:
        s.text(cx, 440, "只有 17–37 個 SNV", "big", "middle", "ink")
    else:                                              # the read that would tell siblings apart: small clone's SNV only (01)
        a, b, y = cx - 50, cx + 50, 416
        for sx, c in ((a, "c2"), (b, "c3")):
            s.circle(sx, y - 26, 9, c, "on", 1.5)
        icons.read(s, a - 55, b + 55, y, [(a, False), (b, True)], sw=5, r=9)
        s.text(b + 72, y + 7, "01", "n", "start", "ink2")
        s.text(cx, 466, "幾乎沒有這種 read", "big", "middle", "ink")

NOTES = (
    "這頁看上星期的做法，HP 分群加讀數配對排樹，哪些樹重建不好。50 棵樹沒有讀錯，read 模擬 5 次，看整棵樹的拓樸；5 次裡至少錯 3 次的有 21 棵，分三類。"
    "前兩類共 14 棵，都是兩群併成一群，少了一個 clone。"
    "左邊 10 棵是 CCF 太接近，只差 0.02 到 0.09，圖上是第 24 棵。其中 3 棵是分群有分開，但是第二群很靠近主幹的 1.0，排樹時又被併掉。"
    "中間 4 棵是小 clone，只有 17 到 37 個 SNV，CCF 差 0.11 到 0.20 還是被大的那群蓋過去，圖上是第 34 棵。"
    "右邊 7 棵群數大多是對的，錯在樹形：兄弟被排成父子，圖上是第 77 棵。要證明是兄弟，要有 read 只帶小群的突變、沒帶大群的突變，也就是 01。"
    "這 7 棵錯的 29 次裡，有 28 次排樹時一條 01 都看不到，剩下的資訊是小的 CCF 可以放進大的裡面，就被排成父子。"
)

write_page("hp-merged", page("hp-merged", "HP 分群＋讀數配對排樹分不好的樹", s, notes=NOTES))
