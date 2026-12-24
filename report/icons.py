"""Shared pictograms for every deck: one function per row of ICONS.md (user 2026-12-24: 「改成共用，並都統一記錄到 icons.md」).

Every function takes the canvas first: `s` is a `lib.S` from the learning site, as re-exported by a deck's slidekit.
Basic shapes stay on the canvas itself (s.star, s.bar, s.circle, s.person, s.arrow); this file holds what is built from them.

    from slidekit import S, page, write_page, icons
    icons.half(s, x, y, 22)

Change a pictogram here, not in a page script. A new pictogram = a function here plus a row in ICONS.md.
Colours are the slidekit names ("c1", "hp1", "mut", ...). Sizes are parameters, shapes are not.
"""
import math

HP11 = "#3FA535"    # reads that carry an alt on HP1 (HP1-1): green, different from the main-clone green c1


# ---- clone nodes and trees ------------------------------------------------------------------------------------

def half(s, x, y, r, left="c2", right="c3", sw=3, rim="ink2"):
    """兩群被併成一群: each half of the circle has the colour of one lumped clone."""
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 0 {x},{y + r} Z" fill="var(--{left})"/>')
    s.raw(f'<path d="M{x},{y - r} A{r},{r} 0 0 1 {x},{y + r} Z" fill="var(--{right})"/>')
    s.circle(x, y, r, None, rim, sw)


def node(s, x, y, r, col, rim="on", op=None):
    """One clone in a small tree: filled circle; "normal" = grey normal cells."""
    s.circle(x, y, r, col, "cellline" if col == "normal" else rim, 2, op=op)


def edge(s, a, b, ra, rb=None, sw=3.5, c="line2", dash=False):
    """Tree branch from the rim of circle a (radius ra) to the rim of circle b (radius rb)."""
    rb = ra if rb is None else rb
    dx, dy = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dy)
    s.line(a[0] + dx / d * ra, a[1] + dy / d * ra, b[0] - dx / d * rb, b[1] - dy / d * rb, c, sw, dash)


def fork(s, m, a, b, r, sw=5, out=(.8, .6), into=(1, 0)):
    """The two branches main clone m -> upper a and lower b. out / into: where a branch leaves / enters the rim, in radii.
    Returns both segments (x1, y1, x2, y2), upper first."""
    segs = []
    for p, sgn in ((a, -1), (b, 1)):
        segs.append((m[0] + r * out[0], m[1] + sgn * r * out[1], p[0] - r * into[0], p[1] - sgn * r * into[1]))
        s.line(*segs[-1], "line2", sw)
    return segs


def chain(s, x, y, cols, r=17, gap=56, sw=3.5, r3=None, lines=True, grow=0, half_sw=3, half_rim="ink2"):
    """直線樹: nodes left to right. cols: colour names; None = empty place; a pair of names = two clones merged into one node.
    r3 = radius of c3 (small clone); grow = extra radius of a merged node; lines=False draws clusters without branches."""
    def rad(c):
        return r + grow if isinstance(c, tuple) else (r3 if c == "c3" and r3 is not None else r)
    pts = [(x + i * gap, y) for i in range(len(cols))]
    if lines:
        for a, b, ca, cb in zip(pts, pts[1:], cols, cols[1:]):
            edge(s, a, b, rad(ca), rad(cb), sw)
    for p, c in zip(pts, cols):
        if isinstance(c, tuple):
            half(s, *p, rad(c), *c, sw=half_sw, rim=half_rim)
        elif c is not None:
            node(s, *p, rad(c), c)
    return pts


def branch(s, x, y, r=17, gap=56, dy=42, sw=3.5, r3=None, out=None, into=None):
    """分支樹: normal -> main -> two subclones. out / into as in fork(); without them branches point at the centres.
    Returns the centres [normal, c1, c2, c3]."""
    r3 = r if r3 is None else r3
    n, c1, c2, c3 = pts = [(x, y), (x + gap, y), (x + 2 * gap, y - dy), (x + 2 * gap, y + dy)]
    edge(s, n, c1, r, sw=sw)
    if out:
        fork(s, c1, c2, c3, r, sw, out, into)
    else:
        edge(s, c1, c2, r, sw=sw)
        edge(s, c1, c3, r, r3, sw=sw)
    for p, c, rr in ((n, "normal", r), (c1, "c1", r), (c2, "c2", r), (c3, "c3", r3)):
        node(s, *p, rr, c)
    return pts


# card w, h, offset between cards | left pad, end of first branch | second branches: x start, x end, dy | x of c1, x and dy of c2 c3, node radius
CARD = {"s": (70, 58, 8, 12, 20, 22, 40, 13, 20, 42, 14, 6), "l": (92, 74, 9, 16, 26, 29, 54, 18, 28, 56, 19, 8)}


def tree_cards(s, x, y, size="l"):
    """很多棵模擬樹: three stacked cards, a small tree on the front one. (x, y) = top left of the front card."""
    w, h, step, pad, stem, b0, b1, bdy, mid, tip, tdy, r = CARD[size]
    for k in (2, 1, 0):
        s.rect(x + k * step, y - k * step, w, h, "on", "line2", r=6, sw=1.5)
    tx, ty = x + pad, y + h / 2
    s.line(tx, ty, tx + stem, ty, "line2", 2.5)
    s.line(tx + b0, ty - 2, tx + b1, ty - bdy, "line2", 2.5)
    s.line(tx + b0, ty + 2, tx + b1, ty + bdy, "line2", 2.5)
    s.circle(tx, ty, r, "normal", "cellline", 1.5)
    s.circle(tx + mid, ty, r, "c1", None)
    s.circle(tx + tip, ty - tdy, r, "c2", None)
    s.circle(tx + tip, ty + tdy, r, "c3", None)


def branch_snv(s, x, y, k, dx=0, below=False):
    """SNV 在樹上哪裡發生: red star on the branch with its number."""
    s.star(x, y, 10, "mut")
    s.text(x - dx, y + 30 if below else y - 16, str(k), "s", "middle", "mut")


# ---- SNV stars ----------------------------------------------------------------------------------------------------

def _star(x, y, r):
    return [(x + (r if i % 2 == 0 else r * .45) * math.cos(-math.pi / 2 + i * math.pi / 5),
             y + (r if i % 2 == 0 else r * .45) * math.sin(-math.pi / 2 + i * math.pi / 5)) for i in range(10)]


def star_on_bar(s, x, y, r, fill="mut", dy=2, sw=2.5):
    """SNV on an HP bar: white outline so the star stays visible on the coloured bar."""
    s.poly(_star(x, y + dy, r), fill, "on", sw)


def gone_star(s, x, y, r, col="mut", dy=2):
    """SNV 已經消失: faint dashed outline where the star was."""
    d = " ".join(f"{a:.1f},{b:.1f}" for a, b in _star(x, y + dy, r))
    s.raw(f'<polygon points="{d}" fill="none" stroke="var(--{col})" stroke-width="2.2" '
          f'stroke-dasharray="4 3" opacity="0.75"/>')


def weak_star(s, x, y, r):
    """弱 call、不可靠的 SNV: red star at 30% opacity on a white backing."""
    s.poly(_star(x, y, r), "on")
    s.poly(_star(x, y, r), "mut", op=.3)


# ---- cells with HP bars, copy-number events -----------------------------------------------------------------------

def gone_bar(s, x, y, w, h, pad=3, r=2, sw=2):
    """丟掉的 HP: empty red dashed box where the bar was. (x, y) = left end, centre line, as s.bar."""
    s.rect(x, y - h / 2 - pad, w, h + 2 * pad, None, "mut", r=r, dash=True, sw=sw)


def cut_bar(s, x, y, w, col, h, g0=.12, g1=.50):
    """染色體缺一段: the bar is broken, the gap sits in a red dashed box. g0, g1 = gap start and end as a share of w."""
    s.bar(x, y, w * g0, col, h)
    s.bar(x + w * g1, y, w * (1 - g1), col, h)
    s.rect(x + w * g0 + 1, y - h / 2 - 5, w * (g1 - g0) - 2, h + 10, None, "mut", r=3, dash=True, sw=2.5)


def hp_cell(s, x, y, r, bars, bw, bh, gap, col="c1", sw=3.5, pad=3, r_gone=2, sw_gone=2):
    """A cell holding HP bars: LOH, copy-neutral LOH, gain, WGD are only different `bars`.
    bars, top to bottom: (hp, stars); hp = "hp1" / "hp2" / "gone" (LOH: dashed box; pad, r_gone, sw_gone go to gone_bar).
    stars: (x offset, radius, colour) or with a 4th item "on_bar" (white outline) or "gone" (lost SNV)."""
    s.circle(x, y, r, "normal" if col == "normal" else "on", "cellline" if col == "normal" else col, sw)
    for i, (hp, stars) in enumerate(bars):
        by = y + (i - (len(bars) - 1) / 2) * gap
        if hp == "gone":
            gone_bar(s, x - bw / 2, by, bw, bh, pad, r_gone, sw_gone)
        else:
            s.bar(x - bw / 2, by, bw, hp, bh)
        for dx, sr, fill, *kind in stars:
            if kind == ["on_bar"]:
                star_on_bar(s, x + dx, by, sr, fill)
            elif kind == ["gone"]:
                gone_star(s, x + dx, by, sr, fill)
            else:
                s.star(x + dx, by, sr, fill)


def snv_cell(s, x, y, r, col, stars=(), step=22, star_r=10, sw=4):
    """A clone that only shows its SNVs (no HP): white cell, coloured rim, stars in a row. stars: colour, or (colour, "gone")."""
    s.circle(x, y, r, "normal" if col == "normal" else "on", "cellline" if col == "normal" else col, 2 if col == "normal" else sw)
    for j, c in enumerate(stars):
        sx = x + (j - (len(stars) - 1) / 2) * step
        gone_star(s, sx, y, star_r, c[0]) if isinstance(c, tuple) else s.star(sx, y, star_r, c)


def bolt(s, x, y, sc=1.0, fill="mut"):
    """拷貝數事件發生在這裡: lightning bolt centred on (x, y); grey ("line2") inside blocked_event."""
    p = [(4, -20), (-9, 2), (-1, 2), (-5, 20), (9, -3), (1, -3), (6, -20)]
    s.poly([(x + a * sc, y + b * sc) for a, b in p], fill, "on", 1.5)


def event_step(s, x1, x2, y, label, r=60):
    """One event turns the cell at x1 into the cell at x2: arrow, red bolt, event name above."""
    s.arrow(x1 + r + 6, y, x2 - r - 6, y, None, "line2", 4, head=12)
    bolt(s, (x1 + x2) / 2, y, 1.25)
    s.text((x1 + x2) / 2, y - 40, label, "big", "middle", "mut")


def blocked_event(s, x1, x2, y, label):
    """這個事件不會發生: dashed grey line from x1, grey bolt crossed out in red at x2, grey event name above."""
    s.line(x1, y, x2 - 10, y, "line2", 4, dash=True)
    bolt(s, x2, y, 1.25, "line2")
    s.xmark(x2, y, 20, "mut", 4)
    s.text(x2, y - 40, label, "big", "middle", "line2")


# ---- reads ----------------------------------------------------------------------------------------------------------

def read_dot(s, x, y, alt, r=7, sw=2.5, alt_r=None):
    """One SNV position on a read: solid red = alt, hollow red circle = ref. The solid dot is 1 px larger unless alt_r is given."""
    if alt:
        s.circle(x, y, r + 1 if alt_r is None else alt_r, "mut")
    else:
        s.circle(x, y, r, "on", "mut", sw)


def read_line(s, x1, x2, y, hexcol=None, sw=2.5):
    """One read: dark line, or any hex colour (HP11 = the read carries an alt on HP1)."""
    if hexcol:
        s.raw(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" stroke="{hexcol}" stroke-width="{sw}" stroke-linecap="round"/>')
    else:
        s.line(x1, y, x2, y, "ink", sw)


def read(s, x1, x2, y, sites, hexcol=HP11, sw=5, r=8, dot_sw=3, alt_r=None):
    """一條 read 跨過幾個 SNV: read line with a dot at every (x, alt)."""
    read_line(s, x1, x2, y, hexcol, sw)
    for x, alt in sites:
        read_dot(s, x, y, alt, r, dot_sw, alt_r)


def pair_line(s, x1, x2, y, p, sw):
    """Read line for the pattern p: green (HP1-1) when it carries an alt, dark otherwise."""
    alt = "1" in p
    read_line(s, x1, x2, y, HP11 if alt else None, sw + alt)


def read_pair(s, x, y, p, r=7, gap=24, pad=12, hp11=False):
    """讀數配對的樣式: short read with two dots, p = "11" / "10" / "01" / "00". hp11=True colours reads with an alt green."""
    pair_line(s, x - pad, x + gap + pad, y, p if hp11 else "", 2.5)
    for k in (0, 1):
        read_dot(s, x + k * gap, y, p[k] == "1", r)


def read_error(s, x, y, r=5):
    """read 上的讀錯: grey dot, smaller than an alt dot."""
    s.circle(x, y, r, "unphased")


# ---- SNV clusters, VAF ------------------------------------------------------------------------------------------------

DOTS = {"s": (4.5, 19, ((0, 0), (9, -7), (-8, -6), (7, 8), (-7, 8), (1, -14))),
        "l": (5, 22, ((0, 0), (10, -8), (-9, -7), (8, 9), (-8, 9), (1, -15)))}


def snv_dots(s, x, y, centres, grouped, size="l", halo=True):
    """分群: six dots per clone around `centres` {clone: (dx, dy)}. grouped=False = grey dots before, True = coloured clusters after."""
    r, hr, off = DOTS[size]
    if grouped and halo:
        for c, (cx, cy) in centres.items():
            s.raw(f'<circle cx="{x + cx}" cy="{y + cy}" r="{hr}" style="fill:var(--{c});opacity:.2"/>')
    for c, (cx, cy) in centres.items():
        for ox, oy in off:
            s.circle(x + cx + ox, y + cy + oy, r, c if grouped else "unphased", None)


def dot_pile(s, x, y, cols, r=6, gap=14):
    """一群 SNV 的 CCF／VAF 分布 (示意): one dot = one SNV, piled up on the axis line y, centred on x.
    cols = one string per column, bottom to top, each digit = clone number ("23" = purple, then yellow on top; "" = empty)."""
    for i, col in enumerate(cols):
        for j, c in enumerate(col):
            s.circle(x + (i - (len(cols) - 1) / 2) * gap, y - r - 3 - j * gap, r, f"c{c}", None)


def dot_key(s, x, y, col="ink2", r=6):
    """Legend of dot_pile: a dot and 「一點＝一個 SNV」. x = left edge, y = text baseline."""
    s.circle(x + r, y - 7, r, col, None)
    s.text(x + 2 * r + 8, y, "一點＝一個 SNV", "s", "start", "ink2")


def vaf_box(s, x, y, frac, w=30, h=58):
    """一個 SNV 的 VAF: white upright box filled red up to the VAF. (x, y) = top centre."""
    s.rect(x - w / 2, y, w, h, "on", "line2", r=3, sw=2)
    s.rect(x - w / 2, y + h * (1 - frac), w, h * frac, "mut", None, r=2)


# ---- people and cell groups -------------------------------------------------------------------------------------------

def tumour_body(s, x, y, h, lens=(15, 320, 66)):
    """身體裡的腫瘤細胞: person with a magnifier on the chest, green cancer cells among grey normal cells.
    lens = (dx, dy, radius) from the top centre (x, y). Returns the centre of the picked cell (red ring)."""
    s.person(x, y, h, "panel2", "line2")
    lx, ly, lr = x + lens[0], y + lens[1], lens[2]
    s.circle(lx, ly, lr, "on", None)
    s.cluster(lx, ly, lr - 12, lr - 12, lambda dx, dy: "c1" if (dx * dx + dy * dy) < .42 else "normal", r=10)
    s.circle(lx, ly, lr, None, "ink2", 7)
    s.line(lx + lr * .72, ly + lr * .72, lx + lr * 1.55, ly + lr * 1.55, "ink2", 12)
    pick = (lx + 16, ly - (lr - 12) + 3 * 10 * 2 * .88)
    s.circle(*pick, 13, None, "mut", 3)
    return pick


def patient(s, x, y, h=210):
    """真實病人: grey person with three clone-coloured cells on the chest, no magnifier. (x, y) = top centre."""
    s.person(x, y, h, "panel3", "line2")
    for dx, dy, c in ((-12, 106, "c1"), (12, 106, "c2"), (0, 127, "c3")):
        s.circle(x + dx * h / 210, y + dy * h / 210, 10 * h / 210, c, "cellline", 1.2)


def cell_group(s, x, y, normal=()):
    """一團細胞: ten cells in rows of 3-4-3 around (x, y). normal = indices of normal cells (grey), e.g. purity 0.6 = four of them."""
    cols, i = ("c1", "c2", "c1", "c3", "c1", "c2", "c1", "c1", "c3", "c2"), 0
    for row, n in enumerate((3, 4, 3)):
        for k in range(n):
            s.circle(x + (k - (n - 1) / 2) * 48, y + (row - 1) * 43, 22, "normal" if i in normal else cols[i], "cellline", 1.5)
            i += 1


def dish(s, x, y, w, h, cells, r=11, label=None):
    """培養瓶: rounded box with cells inside. cells = hex colours, laid out in a grid."""
    s.rect(x, y, w, h, "on", "line2", r=18, sw=2.5)
    cols = max(1, int((w - 16) // (2 * r + 6)))
    for i, c in enumerate(cells):
        cx = x + 14 + r + (i % cols) * (2 * r + 6)
        cy = y + 14 + r + (i // cols) * (2 * r + 6)
        s.raw(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" fill="{c}" stroke="#6F7F76" stroke-width="1.5"/>')
    if label:
        s.text(x + w / 2, y + h + 28, label, "s", "middle", "ink2")


# ---- process marks ------------------------------------------------------------------------------------------------------

def docfile(s, x, y, w=70, h=86, fill="#FFFFFF", stroke="#46574F", band=None):
    """檔案: page with a folded corner; optional coloured band(s) inside = what the reads come from."""
    f = 18
    s.raw(f'<path d="M{x},{y} h{w-f} l{f},{f} v{h-f} h{-w} z" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')
    s.raw(f'<path d="M{x+w-f},{y} v{f} h{f}" fill="none" stroke="{stroke}" stroke-width="2"/>')
    if band:
        n = len(band)
        for i, c in enumerate(band):
            bw = (w - 16) / n
            s.raw(f'<rect x="{x+8+i*bw:.1f}" y="{y+h-26}" width="{bw:.1f}" height="14" fill="{c}"/>')


def dice(s, x, y, sz=46):
    """隨機步驟: die showing five. (x, y) = top left."""
    s.rect(x, y, sz, sz, "on", "ink2", r=9, sw=3)
    for px, py in ((.27, .27), (.73, .27), (.5, .5), (.27, .73), (.73, .73)):
        s.circle(x + sz * px, y + sz * py, sz * .085, "ink2", None)


def equal(s, x, y, ok=True, w=34):
    """重建結果和真值一樣／不一樣: green =, or red = with a slash."""
    col = "c4" if ok else "mut"
    s.line(x - w / 2, y - 8, x + w / 2, y - 8, col, 6)
    s.line(x - w / 2, y + 8, x + w / 2, y + 8, col, 6)
    if not ok:
        s.line(x - 9, y + 20, x + 9, y - 20, col, 5)


TICK = {"s": (9, 2, 8, 11, 9, 4, 8), "m": (11, 3, 9, 13, 11, 5.5, 10), "l": (12, 3, 11, 15, 12, 5, 11)}


def tick(s, x, y, ok, size="s", k=1):
    """通過／不通過: green check or red cross. size = line weight s / m / l, k = scale."""
    a, b, c, d, e, sw, cross = TICK[size]
    if ok:
        s.path(f"M{x - a * k},{y} L{x - b * k},{y + c * k} L{x + d * k},{y - e * k}", "stok", sw)
    else:
        s.xmark(x, y, cross * k, "mut", sw)


def magnifier(s, x, y, r=30):
    """檢查、找原因: magnifier with a small tree in the lens."""
    s.line(x + r * .72, y + r * .72, x + r * 1.5, y + r * 1.5, "ink2", 7)
    s.circle(x, y, r, "on", "ink2", 4)
    s.line(x - 15, y, x - 2, y, "line2", 2.5)
    s.line(x + 2, y - 2, x + 12, y - 10, "line2", 2.5)
    s.line(x + 2, y + 2, x + 12, y + 10, "line2", 2.5)
    s.circle(x - 17, y, 5.5, "normal", "cellline", 1.5)
    s.circle(x, y, 5.5, "c1", None)
    s.circle(x + 14, y - 11, 5.5, "c2", None)
    s.circle(x + 14, y + 11, 5.5, "c3", None)


def badge(s, x, y, k, small=False):
    """特徵編號: circled number, same as the corner badge of a feature page."""
    s.circle(x, y, 17 if small else 25, "on", "hp1", 2.5 if small else 3.5)
    s.text(x, y + (8 if small else 11), str(k), "h" if small else "big", "middle", "hp1")
