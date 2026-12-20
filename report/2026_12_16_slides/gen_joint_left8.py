"""12-16 deck page joint-left8 (user 2026-12-20: 「插入11頁畫聯合分群＋聯合排樹後還沒解決的 8 棵類別」), right after joint-result.
Same drawing as joint-left, without 貼近主幹 (solved by joint ordering: trees 1 20 29 = 5 5 4 of 5).
Source lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads: summary_arms.txt arm joint_hp1 (wrong in >= 3 of 5 runs: 10 24 28 5 9 22 36 77), why_joint.txt
(clusters, 01 reads). CCF 太接近 10 24 28 right 2 0 0 of 5, all 13 wrong runs have only 2 clusters; 兄弟變父子 5 9 22 36 77 right 1 0 1 1 1, no 01 read in all 21 wrong runs.
"""
import math
import re

from slidekit import S, page, write_page

CLOSE, SIB = {10, 24, 28}, {5, 9, 22, 36, 77}
SRC = "../../lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads/summary_arms.txt"
left = re.search(r"^joint_hp1 .*\n.*wrong >=3: \[(.*)\]", open(SRC).read(), re.M)[1]
assert CLOSE | SIB == {int(x) for x in left.split(",")}

GREEN = "#3FA535"                                      # HP1-1 reads, as on read-pairs
W, H, PW, PG = 1200, 540, 588, 24
s = S("joint-left8", W, H)
R, GX = 24, 98
T1, T2, T3 = 156, 272, 366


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


def cross(x, y, k=13):
    s.line(x - k, y - k, x + k, y + k, "mut", 7); s.line(x - k, y + k, x + k, y - k, "mut", 7)


def bump(x, y, h, w, hexc):
    """One clone's spread of CCF, schematic bell."""
    pts = " ".join(f"{x + t * w / 10:.1f},{y - h * math.exp(-(t / 4) ** 2):.1f}" for t in range(-10, 11))
    s.raw(f'<polygon points="{x - w:.1f},{y} {pts} {x + w:.1f},{y}" style="fill:{hexc};opacity:.55" stroke="{hexc}" stroke-width="2.5"/>')


N = "normal"
PANELS = [("CCF 太接近", CLOSE, [None, "c1", ("c2", "c3")], [N, "c1", ("c2", "c3")], R),
          ("兄弟變父子", SIB, [None, "c1", "c2", "c3"], [N, "c1", "c2", "c3"], 16)]
for i, (title, trees, groups, got, r3) in enumerate(PANELS):
    x0 = i * (PW + PG); cx = x0 + PW / 2; tx = x0 + 176
    s.rect(x0, 0, PW, H, "panel", r=14)
    s.text(cx, 46, title, "big", "middle", "ink")
    s.text(cx, 86, f"{len(trees)} 棵", "big", "middle", "mut")
    for y, lab in ((T1, "真值"), (T2, "聯合分群"), (T3, "聯合排樹")):
        s.text(x0 + 70, y + 8, lab, "b", "middle", "ink2")
    ax = x0 + 70
    s.arrow(ax, T1 + 24, ax, T2 - 22, None, "ink2", 3.5, head=11); s.arrow(ax, T2 + 20, ax, T3 - 20, None, "ink2", 3.5, head=11)
    if i == 0:
        row(tx, T1, [N, "c1", "c2", "c3"])
        for k, v, c in ((2, "0.94", "c2"), (3, "0.92", "c3d")):
            s.text(tx + k * GX, T1 + 50, v, "b", "middle", c)
    else:
        branch(tx, T1, r3)
        s.text(tx + 2 * GX + 36, T1 - 27, "0.60", "b", "start", "c2"); s.text(tx + 2 * GX + 36, T1 + 41, "0.19", "b", "start", "c3d")
    row(tx, T2, groups, lines=False, r3=r3); row(tx, T3, got, r3=r3)
    cross(tx + 3 * GX + (0 if i == 0 else 56), T2 if i == 0 else T3)
    if i == 0:                                         # two CCF bells that overlap almost completely
        bump(cx + 10, 470, 50, 92, "#8456C4"); bump(cx - 10, 470, 40, 84, "#D8A31E")
        s.line(cx - 150, 470, cx + 150, 470, "ink2", 2.5); s.text(cx + 162, 477, "CCF", "s", "start", "ink2")
        s.text(cx, 518, "CCF 只差 0.02–0.08", "big", "middle", "ink")
    else:                                              # the read that would tell siblings apart: small clone's SNV only (01)
        a, b, y = cx - 60, cx + 60, 462
        for sx, c in ((a, "c2"), (b, "c3")):
            s.circle(sx, y - 28, 10, c, "on", 1.5)
        s.raw(f'<line x1="{a - 65}" y1="{y}" x2="{b + 65}" y2="{y}" stroke="{GREEN}" stroke-width="6" stroke-linecap="round"/>')
        s.circle(a, y, 10, "on", "mut", 3); s.circle(b, y, 11, "mut")
        s.text(b + 84, y + 7, "01", "n", "start", "ink2")
        s.text(cx, 518, "這種 read 一條都沒有", "big", "middle", "ink")

NOTES = (
    "這頁用的是第 8 頁原本那 50 棵樹，不是第 11 頁的新樹：聯合分群加聯合排樹之後還沒解決的有 8 棵，標準是 5 次模擬至少錯 3 次。第 9 頁的 11 棵裡，貼近主幹的 3 棵已經解決，所以這頁沒有。"
    "每一格從上到下是真值、聯合分群、聯合排樹，紅色叉叉是出錯的那一步。"
    "左邊 3 棵是 CCF 太接近，是第 10、24、28 棵，只差 0.02 到 0.08。錯的 13 次都是分群只分出兩群，後面怎麼排樹都救不回來。圖上是第 24 棵，曲線是示意。"
    "右邊 5 棵是兄弟變父子，是第 5、9、22、36、77 棵。群數對了，是排樹錯。要證明是兄弟，要有只帶小群突變的 read，也就是 01；錯的 21 次，兩群之間一條 01 都沒有。圖上是第 77 棵。"
    "5 次裡對的次數：第 10 棵 2 次，第 24、28、9 棵 0 次，第 5、22、36、77 棵各 1 次。"
)

write_page("joint-left8", page("joint-left8", "聯合分群＋聯合排樹後還沒解決的 8 棵", s, notes=NOTES))
