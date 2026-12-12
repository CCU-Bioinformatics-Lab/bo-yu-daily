"""Page 5 (event-trees): the same 3-clone tree four times, each with one copy-number event on a different clone.

BRIEF.md P5. Tree layout and HP bars follow report/tree_recon_basics/gen_isa.py tree(): normal -> main clone ->
subclone 1 (top) / subclone 2 (bottom); each node holds its HP1/HP2 bars, stars coloured by the clone where the
SNV arose (SNV1 main on HP1, SNV2 subclone 1 on HP2, SNV3 subclone 2 on HP1). Descendants inherit an ancestor's event.
Event drawings match page 4 (body-events), user 2026-12-12: LOH = HP2 gone (empty red dashed box), gain = one extra bar,
copy-neutral LOH = HP2 gone and HP1 copied (two blue bars), WGD = every bar doubled.
New icon (to propose in BRIEF.md): red lightning bolt on the edge = the event happens on this branch.
"""
from slidekit import S, page, write_page

W, H = 1200, 664
s = S("event-trees", W, H)
R = 60            # node radius (bigger than gen_isa's 42 so 4 bars fit)
BW, BH = 86, 12   # bar width / height
SNVCOL = {1: "c1", 2: "c2", 3: "c3"}
SX = {1: -18, 2: 26, 3: 20}   # star x offset on its bar
GAP = {2: 26, 3: 20, 4: 17}  # bar spacing by bar count

PW, PH = 586, 298
PANELS = [(8, 56), (606, 56), (8, 364), (606, 364)]
NODES = {"n": (80, 149), "m": (270, 149), "a": (494, 78), "b": (494, 220)}
COL = {"n": "cellline", "m": "c1", "a": "c2", "b": "c3"}


def base(k):
    """Bars per node with no event: list of (hp colour, stars, broken)."""
    return {"n": [("hp1", (), 0), ("hp2", (), 0)],
            "m": [("hp1", (1,), 0), ("hp2", (), 0)],
            "a": [("hp1", (1,), 0), ("hp2", (2,), 0)],
            "b": [("hp1", (1, 3), 0), ("hp2", (), 0)]}[k]


def bolt(x, y, sc=1.0):
    """Red lightning bolt centred on (x, y): the event happens on this edge."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], "mut", "on", 1.5)


def node(x, y, col, bars):
    if col == "cellline":
        s.circle(x, y, R, "normal", "cellline", 1.5)
    else:
        s.circle(x, y, R, "on", col, 3.5)
    n = len(bars)
    g = GAP[n]
    for i, (hp, stars, broken) in enumerate(bars):
        by = y + (i - (n - 1) / 2) * g
        if broken == 2:  # whole bar gone (user 2026-12-12): empty red dashed box where it was
            s.rect(x - BW / 2, by - BH / 2 - 3, BW, BH + 6, None, "mut", r=2, dash=True, sw=2)
            continue
        if broken:
            half = (BW - 26) / 2
            s.bar(x - BW / 2, by, half, hp, BH)
            s.bar(x + 13, by, half, hp, BH)
            s.rect(x - 13, by - BH / 2 - 3, 26, BH + 6, None, "mut", r=2, dash=True, sw=2)
        else:
            s.bar(x - BW / 2, by, BW, hp, BH)
        for k in stars:
            s.star(x + SX[k], by, 8.5 if n > 2 else 10, SNVCOL[k])


def tree(ox, oy, bars, edge, label):
    P = {k: (ox + x, oy + y) for k, (x, y) in NODES.items()}
    s.rect(ox, oy, PW, PH, "panel", r=14)
    (nx, ny), (mx, my) = P["n"], P["m"]
    s.line(nx + R, ny, mx - R, my, "line2", 5)
    ends = {}
    for k in "ab":
        x, y = P[k]
        sgn = -1 if k == "a" else 1
        x1, y1, x2, y2 = mx + R * .8, my + sgn * R * .6, x - R, y
        s.line(x1, y1, x2, y2, "line2", 5)
        ends[k] = ((x1 + x2) / 2, (y1 + y2) / 2)
    ends["m"] = ((nx + mx) / 2, ny)
    for k in "nmab":
        node(*P[k], COL[k], bars[k])
    bx, by = ends[edge]
    bolt(bx, by, 1.25)
    ly = by - 34 if edge != "b" else by + 52
    if edge == "m":
        ly = by - 74
    s.text(bx, ly, label, "big", "middle", "mut")


def state(event):
    b = {k: list(base(k)) for k in "nmab"}
    if event == "LOH":     # user 2026-12-12: subclone 1 loses HP2 outright; SNV2 arises on HP1 in this example
        b["a"] = [("hp1", (1, 2), 0), ("hp2", (), 2)]
    elif event == "gain":  # subclone 2: one extra HP1 (stars copied)
        b["b"] = [("hp1", (1, 3), 0), ("hp1", (1, 3), 0), ("hp2", (), 0)]
    elif event == "copy-neutral LOH":  # user 2026-12-12: main loses HP2 and copies HP1; subclones inherit two HP1
        b["m"] = [("hp1", (1,), 0), ("hp1", (1,), 0)]
        b["a"] = [("hp1", (1, 2), 0), ("hp1", (1,), 0)]   # later SNVs arise on one copy
        b["b"] = [("hp1", (1, 3), 0), ("hp1", (1,), 0)]
    elif event == "WGD":   # subclone 1: every bar doubled
        b["a"] = [("hp1", (1,), 0), ("hp1", (1,), 0), ("hp2", (2,), 0), ("hp2", (2,), 0)]
    return b


for (ox, oy), (ev, edge) in zip(PANELS, [("LOH", "a"), ("gain", "b"), ("copy-neutral LOH", "m"), ("WGD", "a")]):
    tree(ox, oy, state(ev), edge, ev)

# legend (once): HP1 / HP2 bars
LX = 450
s.bar(LX, 28, 56, "hp1", BH)
s.text(LX + 66, 36, "HP1", "b", "start", "hp1")
s.bar(LX + 170, 28, 56, "hp2", BH)
s.text(LX + 236, 36, "HP2", "b", "start", "hp2")

TITLE = "同一棵 3 clone 樹，四種事件各放在不同 clone"
NOTES = ("這頁是同一棵三個 clone 的樹畫四次，每棵樹只放一個事件，閃電標在事件發生的那條分支上。"
         "每個圓裡的橫條就是這個 clone 的染色體，藍色是 HP1，橘色是 HP2，星星顏色代表 SNV 在哪個 clone 發生。"
         "左上是 LOH 發生在紫色的 subclone 1：它的橘色 HP2 直接不見了，紅色虛線框是原本的位置，只剩一條藍色。"
         "右上是 gain 發生在黃色的 subclone 2：它多了一條 HP1，變成三條。"
         "左下是 copy-neutral LOH 發生在綠色的 main clone：HP2 不見了，但 HP1 多複製一條，條數不變、兩條都是藍色，兩個 subclone 都繼承了這兩條藍色。"
         "右下是 WGD 發生在 subclone 1：整組加倍，兩條藍、兩條橘，星星也跟著加倍。")

write_page("event-trees", page("event-trees", TITLE, s, notes=NOTES))
