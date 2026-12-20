"""12-16 deck page joint-left (after pair-cluster): trees still wrong after joint clustering (user 2026-12-19: 「經過第八頁的改良後，第六頁還剩下那些
演化樹類別無法被解決，插入到第八頁後面，一樣以示意圖為主，文字不要過多」).

Source: lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/why_joint.txt: same 50 trees, 5 runs, whole-tree topology; last week 21 trees wrong in >= 3 of
5 runs, joint clustering + read-pair ordering 11, no new one. Rows = truth, clusters, tree, so the failing step is visible (red cross).
  CCF 太接近   10 24 28: gap 0.02-0.08, clustering still merges two clones, drawn 24
  貼近主幹     1 20 29: second clone 0.02-0.06 below the trunk; clusters are separated, the tree step (total VAF) merges them again, drawn 1
               (the joint model's own tree is right 5/5, 5/5, 4/5)
  兄弟變父子   5 9 22 36 77: no "01" read in all 22 wrong runs, drawn 77
"""
import math
import re

from slidekit import S, page, write_page

CLOSE, TRUNK, SIB = {10, 24, 28}, {1, 20, 29}, {5, 9, 22, 36, 77}
SRC = "../../lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/why_joint.txt"
assert CLOSE | TRUNK | SIB == {int(x) for x in re.findall(r"^tree (\d+) ", open(SRC).read(), re.M)} and len(CLOSE | TRUNK | SIB) == 11

GREEN = "#3FA535"                                      # HP1-1 reads, as on read-pairs
W, H, PW, PG = 1200, 530, 384, 24
s = S("joint-left", W, H)
R, GX = 21, 62
T1, T2, T3 = 156, 272, 362


def half(x, y, r, left, right, sw=3):
    """Merged node (ICONS 兩群被併成一群)."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, "ink2", sw)


def row(x, y, cols, lines=True, r3=R):
    """Nodes left to right; a tuple = merged pair."""
    for i, c in enumerate(cols):
        cx, r = x + i * GX, r3 if c == "c3" else R
        if lines and i + 1 < len(cols):
            nr = r3 if cols[i + 1] == "c3" else R
            s.line(cx + r, y, cx + GX - nr, y, "line2", 3.5)
        if c is None:
            continue
        half(cx, y, R + 1, *c) if isinstance(c, tuple) else s.circle(cx, y, r, c, "cellline" if c == "normal" else "on", 2)


def branch(x, y, r3):
    row(x, y, ["normal", "c1"])
    for dy, c, r in ((-34, "c2", R), (34, "c3", r3)):
        d = math.hypot(GX, dy); ux, uy = GX / d, dy / d
        s.line(x + GX + ux * R, y + uy * R, x + 2 * GX - ux * r, y + dy - uy * r, "line2", 3.5)
        s.circle(x + 2 * GX, y + dy, r, c, "on", 2)


def cross(x, y, k=11):
    s.line(x - k, y - k, x + k, y + k, "mut", 6); s.line(x - k, y + k, x + k, y - k, "mut", 6)


N = "normal"
PANELS = [("CCF 太接近", CLOSE, [None, "c1", ("c2", "c3")], [N, "c1", ("c2", "c3")], 2, R),
          ("貼近主幹", TRUNK, [None, "c1", "c2", "c3"], [N, ("c1", "c2"), "c3"], 3, R),
          ("兄弟變父子", SIB, [None, "c1", "c2", "c3"], [N, "c1", "c2", "c3"], 3, 14)]
for i, (title, trees, groups, got, bad, r3) in enumerate(PANELS):
    x0 = i * (PW + PG); cx = x0 + PW / 2; tx = x0 + 131
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(cx, 46, title, "big", "middle", "ink")
    s.text(cx, 86, f"{len(trees)} 棵", "big", "middle", "mut")
    ax = x0 + 56                                       # labels name the architecture (user 2026-12-20: 「看清楚是甚麼架構」)
    for y, lab in ((T1 + 8, "真值"), (T2 + 8, "聯合分群"), (T3 - 3, "read_pair"), (T3 + 21, "排樹")):
        s.text(ax, y, lab, "b", "middle", "ink2")
    if i < 2:
        row(tx, T1, [N, "c1", "c2", "c3"])
        for k, v, c in (((2, "0.94", "c2"), (3, "0.92", "c3d")) if i == 0 else ((1, "1.00", "c1"), (2, "0.95", "c2"))):
            s.text(tx + k * GX, T1 + 46, v, "b", "middle", c)
    else:
        branch(tx, T1, r3)
        s.text(tx + 2 * GX + 30, T1 - 27, "0.60", "b", "start", "c2"); s.text(tx + 2 * GX + 30, T1 + 41, "0.19", "b", "start", "c3d")
    s.arrow(ax, T1 + 26, ax, T2 - 24, None, "ink2", 3.5, head=11); s.arrow(ax, T2 + 22, ax, T3 - 26, None, "ink2", 3.5, head=11)
    row(tx, T2, groups, lines=False, r3=r3); row(tx, T3, got, r3=r3)
    n, y = (len(groups), T2) if bad == 2 else (len(got), T3)
    cross(min(tx + n * GX - 8, x0 + PW - 20), y)
    if i == 0:
        s.text(cx, 470, "CCF 只差 0.02–0.08", "big", "middle", "ink")
    elif i == 1:
        s.text(cx, 470, "分群分開，排樹又併掉", "big", "middle", "ink")
    else:                                              # the read that would tell siblings apart: small clone's SNV only (01)
        a, b, y = cx - 50, cx + 50, 446
        for sx, c in ((a, "c2"), (b, "c3")):
            s.circle(sx, y - 26, 9, c, "on", 1.5)
        s.raw(f'<line x1="{a - 55}" y1="{y}" x2="{b + 55}" y2="{y}" stroke="{GREEN}" stroke-width="5" stroke-linecap="round"/>')
        s.circle(a, y, 9, "on", "mut", 3); s.circle(b, y, 10, "mut")
        s.text(b + 72, y + 7, "01", "n", "start", "ink2")
        s.text(cx, 498, "這種 read 一條都沒有", "big", "middle", "ink")

NOTES = (
    "這頁的架構是聯合分群加 read_pair 排樹，就是第 10 頁右邊那根：分群同時用 HP 和讀數配對，排樹只用讀數配對，還沒換成聯合排樹。第 8 頁那 21 棵救回 10 棵，還剩 11 棵，5 次裡至少錯 3 次，沒有新增錯的樹。小 clone 那一類 4 棵全部救回，所以這頁沒有。"
    "每一格從上到下是真值、聯合分群、read_pair 排樹，紅色叉叉是出錯的那一步。"
    "左邊 3 棵是 CCF 太接近，只差 0.02 到 0.08，分群還是併在一起。圖上是第 24 棵，跨到兩群的 read 幾乎兩個突變都帶，分不出來。"
    "中間 3 棵是第二群貼近主幹，CCF 只比主幹低 0.02 到 0.06。分群其實已經分開了，是排樹那一步又把它併回主幹。圖上是第 1 棵。"
    "這一類換成第 12 頁的聯合排樹就解決了：這 3 棵分別對 5 次、5 次、4 次。另外兩類 8 棵還是沒解決。"
    "右邊 5 棵是兄弟變父子，圖上是第 77 棵。要證明是兄弟，要有只帶小群突變的 read，也就是 01。這 5 棵錯的 22 次，兩群之間一條 01 都沒有。"
)

write_page("joint-left", page("joint-left", "聯合分群＋read_pair 排樹後還沒解決的 11 棵", s, notes=NOTES))
