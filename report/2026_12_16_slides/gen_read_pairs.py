"""12-16 deck page 8 (read-pairs): one long read covering two SNVs gives a pattern 11 / 10 / 01 / 00 (BRIEF.md P8).

Top: HP1 bar, SNV1 and SNV2 positions, four long reads spanning both (solid red dot = carries the SNV,
hollow red circle = does not; ICONS.md read row), each read's pattern on the same row to the right.
Middle: three relations, each a tiny 3-clone tree (grey normal -> green main -> purple / yellow subclones,
same shape as gen_sc_tree.py) with red stars 1 / 2 where SNV1 / SNV2 arose, and the four patterns with ✓ / ✗:
same clone 11 00; ancestor -> descendant 11 10 00 (no 01); siblings 10 01 00 (no 11).
Bottom (F-4, baseline left): CONIPHER = two separate VAF bars, nothing linking them; diplosim = same bars plus
reads spanning both SNVs. Pure picture, no sentences.
"""
from slidekit import S, page, write_page

W, H = 1200, 600
s = S("read-pairs", W, H)
PAT = ["11", "10", "01", "00"]
HP11 = "#3FA535"          # reads with any alt = HP1-1 (user comment 2026-12-19, same green as hp-cluster)


def readline(x1, y, x2, p, sw):
    """Read line: green when it carries an alt (HP1-1), dark otherwise."""
    if "1" in p:
        s.raw(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" stroke="{HP11}" stroke-width="{sw + 1}" stroke-linecap="round"/>')
    else:
        s.line(x1, y, x2, y, "ink", sw)


def hp11(x, y):
    s.raw(f'<text x="{x}" y="{y}" text-anchor="end" class="b" style="fill:{HP11}">HP1-1</text>')


def site(x, y, on, r=7):
    """One SNV position on a read: solid red dot = carries it, hollow red circle = does not."""
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2.5)


def glyph(x, y, p, r=7, gap=24):
    """Pattern glyph: two dots on a short read stub."""
    readline(x - 12, y, x + gap + 12, p, 2.5)
    site(x, y, p[0] == "1", r)
    site(x + gap, y, p[1] == "1", r)


def tick(x, y, ok):
    if ok:
        s.path(f"M{x - 9},{y} L{x - 2},{y + 8} L{x + 11},{y - 9}", "stok", 4)
    else:
        s.xmark(x, y, 8, "mut", 4)


# ---- top: reads across two SNVs on HP1 --------------------------------------------------------------------
X0, X1 = 110, 700
SX1, SX2 = 300, 520
s.text(X0 - 14, 49, "HP1", "b", "end", "hp1")
s.bar(X0, 42, X1 - X0, "hp1", 16)
s.text(X1 + 20, 49, "模擬：read 長 20 kb、每 Mb 5 個 SNV", "b", "start", "ink2")  # user comment 2026-12-13
s.text(SX1, 20, "SNV1", "b", "middle", "mut")
s.text(SX2, 20, "SNV2", "b", "middle", "mut")
for sx in (SX1, SX2):
    s.line(sx, 52, sx, 160, "line2", 1.5, dash=True)
READS = [(150, 640), (210, 690), (130, 600), (240, 670)]
GX = 800
for j, ((a, b), p) in enumerate(zip(READS, PAT)):
    y = 72 + j * 26
    readline(a, y, b, p, 3)
    if "1" in p:
        hp11(X0 - 14, y + 7)
    site(SX1, y, p[0] == "1")
    site(SX2, y, p[1] == "1")
    s.arrow(b + 14, y, GX - 30, y, None, "line2", 2, head=7)
    glyph(GX, y, p)
    s.text(GX + 54, y + 7, p, "n", "start", "ink")

# legend (user comment 2026-12-12): solid red = alt, hollow = ref
LGX = 1000
site(LGX, 85, True); s.text(LGX + 20, 92, "alt", "b", "start", "ink")
site(LGX, 125, False); s.text(LGX + 20, 132, "ref", "b", "start", "ink")

# ---- middle: three relations --------------------------------------------------------------------------------
PY0, PY1 = 172, 412
PW, PGAP, PX0 = 373, 20, 15
RELS = [
    ("同一 clone", {"1": "nm", "2": "nm"}, {"11", "00"}),
    ("祖先→後代", {"1": "nm", "2": "m1"}, {"11", "10", "00"}),
    ("兄弟", {"1": "m1", "2": "m2"}, {"10", "01", "00"}),
]
for i, (name, where, ok) in enumerate(RELS):
    x0 = PX0 + i * (PW + PGAP)
    s.rect(x0, PY0, PW, PY1 - PY0, "panel", r=12)
    s.text(x0 + PW / 2, PY0 + 30, name, "h", "middle", "ink")
    # tiny tree
    cy = 305
    nrm, mn, s1, s2 = (x0 + 22, cy), (x0 + 114, cy), (x0 + 168, cy - 56), (x0 + 168, cy + 56)
    rn, rc = 14, 19
    s.line(nrm[0] + rn, cy, mn[0] - rc, cy, "line2", 4)
    for c in (s1, s2):
        sg = -1 if c[1] < cy else 1
        s.line(mn[0] + rc * .7, cy + sg * rc * .7, c[0] - rc * .7, c[1] - sg * rc * .7, "line2", 4)
    s.circle(*nrm, rn, "normal", "cellline", 1.5)
    for (x, y), col in [(mn, "c1"), (s1, "c2"), (s2, "c3")]:
        s.circle(x, y, rc, "on", col, 3.5)
    # SNV stars on the edge where each arose
    edges = {"nm": ((nrm[0] + rn + mn[0] - rc) / 2, cy),
             "m1": ((mn[0] + s1[0]) / 2 - 2, (cy + s1[1]) / 2 - 4),
             "m2": ((mn[0] + s2[0]) / 2 - 2, (cy + s2[1]) / 2 + 4)}
    if where["1"] == where["2"]:          # both on the same edge: side by side
        ex, ey = edges["nm"]
        pos = {"1": (ex - 12, ey), "2": (ex + 12, ey)}
    else:
        pos = {k: edges[v] for k, v in where.items()}
    for k, (x, y) in pos.items():
        s.star(x, y, 10, "mut")
        up = where[k] != "m2"
        s.text(x - (8 if where[k] in ("m1", "m2") else 0), y - 16 if up else y + 30, k, "s", "middle", "mut")
    # patterns with ✓ / ✗
    gx = x0 + 262
    for j, p in enumerate(PAT):
        y = 238 + j * 44
        glyph(gx, y, p, r=6, gap=22)
        s.text(gx - 30, y + 7, p, "n", "end", "ink")
        tick(gx + 78, y, p in ok)

# ---- bottom: CONIPHER (left) vs diplosim (right) ------------------------------------------------------------
BY0 = 426
s.line(600, BY0, 600, H - 4, "ink", 3)
for k, (x0, name) in enumerate([(15, "CONIPHER"), (615, "diplosim")]):
    s.rect(x0, BY0, 570, H - 4 - BY0, "panel", r=12)
    s.text(x0 + 110, BY0 + 95, name, "big", "middle", "ink")
    b1, b2 = x0 + 300, x0 + 470
    for bx, frac in ((b1, .55), (b2, .3)):
        s.text(bx, BY0 + 28, "SNV" + ("1" if bx == b1 else "2"), "b", "middle", "mut")
        top, hgt = BY0 + 38, 58
        s.rect(bx - 15, top, 30, hgt, "on", "line2", r=3, sw=2)
        s.rect(bx - 15, top + hgt * (1 - frac), 30, hgt * frac, "mut", None, r=2)
    if k == 0:  # user comment 2026-12-12: CONIPHER reads cover only their own site, none spans both SNVs
        for bx, pats in ((b1, [1, 1, 0]), (b2, [1, 0, 0])):
            for j, on in enumerate(pats):
                y = BY0 + 116 + j * 18
                s.line(bx - 50, y, bx + 50, y, "ink", 2.5)
                site(bx, y, on == 1, 5)
        tick((b1 + b2) / 2, BY0 + 134, False)
    else:
        for j, p in enumerate(["11", "10", "00"]):
            y = BY0 + 116 + j * 18
            readline(b1 - 50, y, b2 + 50, p, 2.5)
            site(b1, y, p[0] == "1", 5)
            site(b2, y, p[1] == "1", 5)
        hp11(b1 - 60, BY0 + 132)
        tick(b2 + 80, BY0 + 134, True)

TITLE = "讀數配對：一條 long read 跨過兩個 SNV"
NOTES = ("上面是 HP1 上的兩個 SNV。每條線是一條 long read，同時蓋住兩個位置；實心紅點是 alt，帶這個突變，空心圈是 ref，沒帶；"
         "所以一條 read 給出 11、10、01、00 其中一種。只要帶任何一個 alt，這條 read 就是 HP1-1，畫成綠色；兩個都沒帶的 00 是 HP1，維持黑色。模擬設定是 read 長 20 kb、每 Mb 5 個 SNV。"
         "中間三格：兩個 SNV 都在 main，同一 clone，只有 11 和 00；"
         "SNV1 在 main、SNV2 在 subclone，祖先到後代，不會有 01；"
         "兩個 SNV 在兩個兄弟 subclone，不會有 11。"
         "下面左邊 CONIPHER 每個 SNV 各自一個長條，read 只蓋住自己的位點，沒有一條穿過兩個 SNV；"
         "右邊 diplosim 照真值樹產生跨過兩個 SNV 的 read，就有這些樣式。")

write_page("read-pairs", page("read-pairs", TITLE, s, notes=NOTES))
