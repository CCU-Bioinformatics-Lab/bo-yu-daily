"""12-23 deck page 8 (read-pairs): one long read covering two SNVs gives a pattern 11 / 10 / 01 / 00 (BRIEF.md P8).

Top: HP1 bar, SNV1 and SNV2 positions, four long reads spanning both (solid red dot = carries the SNV,
hollow red circle = does not; ICONS.md read row), each read's pattern on the same row to the right.
Middle: three relations, each a tiny 3-clone tree (grey normal -> green main -> purple / yellow subclones,
same shape as gen_sc_tree.py) with red stars 1 / 2 where SNV1 / SNV2 arose, and the four patterns with ✓ / ✗:
same clone 11 00; ancestor -> descendant 11 10 00 (no 01); siblings 10 01 00 (no 11).
Bottom (F-4, baseline left): CONIPHER = two separate VAF bars, nothing linking them; diplosim = same bars plus
reads spanning both SNVs. Pure picture, no sentences.
"""
from slidekit import S, page, write_page, icons

W, H = 1200, 600
s = S("read-pairs", W, H)
PAT = ["11", "10", "01", "00"]


def hp11(x, y):
    s.raw(f'<text x="{x}" y="{y}" text-anchor="end" class="b" style="fill:{icons.HP11}">HP1-1</text>')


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
    icons.pair_line(s, a, b, y, p, 3)
    if "1" in p:
        hp11(X0 - 14, y + 7)
    icons.read_dot(s, SX1, y, p[0] == "1")
    icons.read_dot(s, SX2, y, p[1] == "1")
    s.arrow(b + 14, y, GX - 30, y, None, "line2", 2, head=7)
    icons.read_pair(s, GX, y, p, hp11=True)
    s.text(GX + 54, y + 7, p, "n", "start", "ink")

# legend (user comment 2026-12-12): solid red = alt, hollow = ref
LGX = 1000
icons.read_dot(s, LGX, 85, True); s.text(LGX + 20, 92, "alt", "b", "start", "ink")
icons.read_dot(s, LGX, 125, False); s.text(LGX + 20, 132, "ref", "b", "start", "ink")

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
    icons.fork(s, mn, s1, s2, rc, 4, (.7, .7), (.7, .7))
    s.circle(*nrm, rn, "normal", "cellline", 1.5)
    for (x, y), col in [(mn, "c1"), (s1, "c2"), (s2, "c3")]:
        icons.snv_cell(s, x, y, rc, col, sw=3.5)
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
        icons.branch_snv(s, x, y, k, dx=8 if where[k] in ("m1", "m2") else 0, below=where[k] == "m2")
    # patterns with ✓ / ✗
    gx = x0 + 262
    for j, p in enumerate(PAT):
        y = 238 + j * 44
        icons.read_pair(s, gx, y, p, r=6, gap=22, hp11=True)
        s.text(gx - 30, y + 7, p, "n", "end", "ink")
        icons.tick(s, gx + 78, y, p in ok)

# ---- bottom: CONIPHER (left) vs diplosim (right) ------------------------------------------------------------
BY0 = 426
s.line(600, BY0, 600, H - 4, "ink", 3)
for k, (x0, name) in enumerate([(15, "CONIPHER"), (615, "diplosim")]):
    s.rect(x0, BY0, 570, H - 4 - BY0, "panel", r=12)
    s.text(x0 + 110, BY0 + 95, name, "big", "middle", "ink")
    b1, b2 = x0 + 300, x0 + 470
    for bx, frac in ((b1, .55), (b2, .3)):
        s.text(bx, BY0 + 28, "SNV" + ("1" if bx == b1 else "2"), "b", "middle", "mut")
        icons.vaf_box(s, bx, BY0 + 38, frac)
    if k == 0:  # user comment 2026-12-12: CONIPHER reads cover only their own site, none spans both SNVs
        for bx, pats in ((b1, [1, 1, 0]), (b2, [1, 0, 0])):
            for j, on in enumerate(pats):
                y = BY0 + 116 + j * 18
                s.line(bx - 50, y, bx + 50, y, "ink", 2.5)
                icons.read_dot(s, bx, y, on == 1, 5)
        icons.tick(s, (b1 + b2) / 2, BY0 + 134, False)
    else:
        for j, p in enumerate(["11", "10", "00"]):
            y = BY0 + 116 + j * 18
            icons.pair_line(s, b1 - 50, b2 + 50, y, p, 2.5)
            icons.read_dot(s, b1, y, p[0] == "1", 5)
            icons.read_dot(s, b2, y, p[1] == "1", 5)
        hp11(b1 - 60, BY0 + 132)
        icons.tick(s, b2 + 80, BY0 + 134, True)

TITLE = "讀數配對：一條 long read 跨過兩個 SNV"
NOTES = ("上面是 HP1 上的兩個 SNV。每條線是一條 long read，同時蓋住兩個位置；實心紅點是 alt，帶這個突變，空心圈是 ref，沒帶；"
         "所以一條 read 給出 11、10、01、00 其中一種。只要帶任何一個 alt，這條 read 就是 HP1-1，畫成綠色；兩個都沒帶的 00 是 HP1，維持黑色。模擬設定是 read 長 20 kb、每 Mb 5 個 SNV。"
         "中間三格：兩個 SNV 都在 main，同一 clone，只有 11 和 00；"
         "SNV1 在 main、SNV2 在 subclone，祖先到後代，不會有 01；"
         "兩個 SNV 在兩個兄弟 subclone，不會有 11。"
         "下面左邊 CONIPHER 每個 SNV 各自一個長條，read 只蓋住自己的位點，沒有一條穿過兩個 SNV；"
         "右邊 diplosim 照真值樹產生跨過兩個 SNV 的 read，就有這些樣式。")

write_page("read-pairs", page("read-pairs", TITLE, s, notes=NOTES))
