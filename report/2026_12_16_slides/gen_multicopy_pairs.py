"""12-16 deck page 10 (multicopy-pairs): read pairs in a region where HP1 has two copies (BRIEF.md P10).

Top: three cells (white circle, green outline, as page 4), each holding HP1 copy 1, HP1 copy 2 and HP2.
SNV1 / SNV2 are red stars on the HP1 copies. Each read comes from ONE copy: an arrow runs from each copy
to the read pattern it gives (ICONS.md read-pair glyph, solid red = alt, hollow = ref).
  both copies carry both SNVs -> 11, 11; only copy 1 -> 11, 00; copy 1 SNV1, copy 2 SNV2 -> 10, 01.
Bottom (black divider, as pages 7-9): diplosim default (each position on its own) -> 11, 10, 01 together, ✗,
22–45%; diplosim copy-tree mode (--pair-copy-tree) -> 11, 10, 00 only, ✓, 0.4–1.5%; 實際結果 ONT 0.2–0.6%.
Pure picture, no sentences.
"""
from slidekit import S, page, write_page, tag, lib, SIZES

W, H = 1200, 640
s = S("multicopy-pairs", W, H)


def site(x, y, on, r=7):
    if on:
        s.circle(x, y, r + 1, "mut")
    else:
        s.circle(x, y, r, "on", "mut", 2.5)


def glyph(x, y, p, r=7, gap=24):
    s.line(x - 12, y, x + gap + 12, y, "ink", 2.5)
    site(x, y, p[0] == "1", r)
    site(x + gap, y, p[1] == "1", r)


def tick(x, y, ok, size=1.0):
    if ok:
        s.path(f"M{x - 12 * size},{y} L{x - 3 * size},{y + 11 * size} L{x + 15 * size},{y - 12 * size}", "stok", 5)
    else:
        s.xmark(x, y, 11 * size, "mut", 5)


# ---- legend ------------------------------------------------------------------------------------------------
site(1110, 18, True); s.text(1128, 25, "alt", "b", "start", "ink")
site(1110, 48, False); s.text(1128, 55, "ref", "b", "start", "ink")

# ---- top: three cases --------------------------------------------------------------------------------------
CASES = [  # stars on (copy1, copy2): which of SNV1, SNV2; reads from copy 1, copy 2
    (("12", "12"), ("11", "11")),
    (("12", ""), ("11", "00")),
    (("1", "2"), ("10", "01")),
]
PW, PX0, PGAP = 370, 15, 20
CY, CR = 178, 102
BW, BH = 140, 18
for i, ((st1, st2), reads) in enumerate(CASES):
    x0 = PX0 + i * (PW + PGAP)
    cx = x0 + 150
    s.circle(cx, CY, CR, "on", "c1", 5)
    bx = cx - BW / 2 + 8
    ys = [CY - 38, CY, CY + 40]
    sx = {"1": bx + 30, "2": bx + 104}
    s.text(sx["1"], CY - CR - 12, "SNV1", "b", "middle", "mut")
    s.text(sx["2"], CY - CR - 12, "SNV2", "b", "middle", "mut")
    for y, col in zip(ys, ["hp1", "hp1", "hp2"]):
        s.bar(bx, y, BW - 8, col, BH)
    s.text(bx - 8, ys[0] + 7, "1", "b", "end", "hp1")
    s.text(bx - 8, ys[1] + 7, "2", "b", "end", "hp1")
    for y, stars in ((ys[0], st1), (ys[1], st2)):
        for k in stars:
            s.star(sx[k], y, 12, "mut")
    if i == 0:
        s.text(x0 + 20, (ys[0] + ys[1]) / 2 + 7, "HP1", "b", "middle", "hp1")
        s.text(x0 + 20, ys[2] + 7, "HP2", "b", "middle", "hp2")
    # one read per copy: arrow from the copy to its pattern
    gx = x0 + 292
    for j, p in enumerate(reads):
        ry = CY - 40 + j * 70
        s.arrow(bx + BW - 2, ys[j], gx - 22, ry, None, "line2", 2.5, head=8)
        glyph(gx, ry, p)
        s.text(gx + 12, ry + 34, p, "n", "middle", "ink")

# ---- bottom: diplosim default vs copy-tree mode ------------------------------------------------------------
BY0, BY1 = 300, H - 4
s.line(600, BY0, 600, BY1, "ink", 3)
PANELS = [
    (15, "預設", ["11", "10", "01"], False, "22–45%"),
    (615, "拷貝樹", ["11", "10", "00"], True, "0.4–1.5%"),
]
for x0, mode, pats, ok, pct in PANELS:
    s.rect(x0, BY0, 570, BY1 - BY0, "panel", r=12)
    s.text(x0 + 285, BY0 + 42, "diplosim", "big", "middle", "ink")
    s.text(x0 + 285, BY0 + 76, mode, "h", "middle", "ink2")
    gx0 = x0 + 70
    for j, p in enumerate(pats):
        gx = gx0 + j * 110
        glyph(gx, BY0 + 140, p, r=9, gap=30)
        s.text(gx + 15, BY0 + 180, p, "n", "middle", "ink")
    tick(x0 + 430, BY0 + 140, ok, 1.6)
    s.text(x0 + 285, BY0 + 250, pct, "big", "middle", "stok" if ok else "mut")

# real data marker in the copy-tree panel
w = lib.width("實際結果", SIZES["s"]) + 24
tw = w + 12 + lib.width("ONT 0.2–0.6%", SIZES["b"])
tx = 615 + 285 - tw / 2
tag(s, tx, BY0 + 300, "實際結果")
s.text(tx + w + 12, BY0 + 300, "ONT 0.2–0.6%", "b", "start", "c4")

TITLE = "多拷貝區的配對：一條 read 只來自一份拷貝"
NOTES = ("這裡 HP1 有兩份拷貝，標 1 和 2，一條 read 只來自其中一份。"
         "左邊兩份都帶兩個 SNV，read 全是 11；中間只有拷貝 1 帶，就有 11 和 00；"
         "右邊拷貝 1 帶 SNV1、拷貝 2 帶 SNV2，read 變成 10 和 01，同一個 clone 卻像兄弟。"
         "真實拷貝之間是一棵拷貝樹，11、10、01 幾乎不會同時出現，ONT 只有 0.2 到 0.6%。"
         "下面左邊 diplosim 預設每個位置各自決定，有 22 到 45%；"
         "右邊拷貝樹模式加上讀錯是 0.4 到 1.5%。CONIPHER 完全沒有讀數配對。")

write_page("multicopy-pairs", page("multicopy-pairs", TITLE, s, notes=NOTES))
