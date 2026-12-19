"""12-16 deck page flow-features (user 2026-12-19: 「把第二頁的流程圖，改成diplosim加上hp分向和讀數配對模擬，插入到第二頁後面，並且刪除掉baseline的部分」).
Same flow as validation-flow (page before) with one lane only: diplosim -> HP phasing + read pairs -> haploclone (cluster, order the tree) -> compare with
the true tree. The no-feature lane, the bar comparison and the 下一個特徵 loop are gone.
"""
import math

from slidekit import S, page, write_page, docfile, lib

W, H = 1200, 520
s = S("flow-features", W, H)
ARW = dict(c="ink2", sw=4, head=14)
YA, YB = 196, 396          # file HP, file read pairs
YM = (YA + YB) / 2
GREEN = "#3FA535"          # HP1-1 reads, as on read-pairs


# ---- small pictograms ----------------------------------------------------------------------------------
def half_node(x, y, r, left="c2", right="c3"):
    """ICONS.md 兩群被併成一群: a circle, each half in one of the two lumped clones' colours."""
    s.path(f"M{x} {y - r} A{r} {r} 0 0 0 {x} {y + r} Z", c=None, fill=left)
    s.path(f"M{x} {y - r} A{r} {r} 0 0 1 {x} {y + r} Z", c=None, fill=right)
    s.circle(x, y, r, None, "on", 2)


def tree(x0, yc, R=14, dx=48, dy=30, merged=False, sw=3.5):
    """normal -> main clone -> two subclones (pages 1, 5 style); merged=True draws 3 clones lumped into 2."""
    nrm, c1 = (x0, yc), (x0 + dx, yc)
    s.line(nrm[0] + R, yc, c1[0] - R, yc, "line2", sw)
    s.circle(*nrm, R, "normal", "cellline", 2)
    if merged:
        c23 = (x0 + 2 * dx, yc)
        s.line(c1[0] + R, yc, c23[0] - R, yc, "line2", sw)
        s.circle(*c1, R, "c1", "on", 2)
        half_node(*c23, R)
        return x0 + 2 * dx + R
    c2, c3 = (x0 + 2 * dx, yc - dy), (x0 + 2 * dx, yc + dy)
    s.line(c1[0] + R * .8, yc - R * .6, c2[0] - R * .8, c2[1] + R * .5, "line2", sw)
    s.line(c1[0] + R * .8, yc + R * .6, c3[0] - R * .8, c3[1] - R * .5, "line2", sw)
    s.circle(*c1, R, "c1", "on", 2)
    s.circle(*c2, R, "c2", "on", 2)
    s.circle(*c3, R, "c3", "on", 2)
    return x0 + 2 * dx + R


def dice(x, y, sz=46):
    s.rect(x, y, sz, sz, "on", "ink2", r=9, sw=3)
    for px, py in ((.27, .27), (.73, .27), (.5, .5), (.27, .73), (.73, .73)):
        s.circle(x + sz * px, y + sz * py, sz * .085, "ink2", None)


def equal(x, y, ok=True, w=34):
    """A drawn = sign; with a red slash it means 'not the same'."""
    col = "c4" if ok else "mut"
    s.line(x - w / 2, y - 8, x + w / 2, y - 8, col, 6)
    s.line(x - w / 2, y + 8, x + w / 2, y + 8, col, 6)
    if not ok:
        s.line(x - 9, y + 20, x + 9, y - 20, col, 5)


# ---- 1. diplosim: dice + 50 trees ----
SX, SW, SY, SH = 10, 206, 186, 220
SC = SX + SW / 2
s.rect(SX, SY, SW, SH, "panel", "ink2", r=18, sw=3)
s.text(SC, SY + 42, "diplosim", "h", "middle", "ink")
dice(SX + 16, SY + 78, 54)
for k in (2, 1, 0):
    cx, cy = SX + 88 + k * 9, SY + 76 - k * 9
    s.rect(cx, cy, 92, 74, "on", "line2", r=6, sw=1.5)
    if k == 0:
        tx, ty = cx + 16, cy + 37
        s.line(tx, ty, tx + 26, ty, "line2", 2.5)
        s.line(tx + 29, ty - 2, tx + 54, ty - 18, "line2", 2.5)
        s.line(tx + 29, ty + 2, tx + 54, ty + 18, "line2", 2.5)
        for x, y, c in ((tx, ty, "normal"), (tx + 28, ty, "c1"), (tx + 56, ty - 19, "c2"), (tx + 56, ty + 19, "c3")):
            s.circle(x, y, 8, c, "cellline" if c == "normal" else None, 1.5)
s.text(SX + 134, SY + 190, "50 棵", "b", "middle", "ink")

# ---- 2. the two simulated features ----
JX = SX + SW + 26
s.line(SX + SW, YM, JX, YM, "ink2", 4)
s.line(JX, YA, JX, YB, "ink2", 4)
FX, FW, FH = JX + 34, 138, 124
for y, lab in ((YA, "HP 分相"), (YB, "讀數配對")):
    s.arrow(JX, y, FX - 6, y, **ARW)
    docfile(s, FX, y - FH / 2, w=FW, h=FH)
    s.text(FX + FW / 2, y + FH / 2 + 32, lab, "h", "middle", "ink")
for i, (dx, w, c) in enumerate([(0, 46, "hp1"), (56, 52, "hp2"), (14, 60, "hp1"), (82, 32, "hp2"), (0, 34, "hp2"), (44, 60, "hp1")]):
    s.bar(FX + 12 + dx, YA - 34 + (i // 2) * 24, w, c, 11)
s.text(FX + 42, YA + 48, "HP1", "s", "middle", "hp1"); s.text(FX + 96, YA + 48, "HP2", "s", "middle", "hp2")
for j, p in enumerate(("11", "10", "01", "00")):
    y = YB - 32 + j * 25
    col = GREEN if "1" in p else "#1F2A37"
    s.raw(f'<line x1="{FX + 16}" y1="{y}" x2="{FX + FW - 16}" y2="{y}" stroke="{col}" stroke-width="4" stroke-linecap="round"/>')
    for x, on in ((FX + 46, p[0] == "1"), (FX + 92, p[1] == "1")):
        s.circle(x, y, 7, "mut") if on else s.circle(x, y, 6.5, "on", "mut", 2.5)

# ---- 3. haploclone: dots -> groups -> tree ----
BX, BW, BY, BH = FX + FW + 92, 420, 148, 300
KX = FX + FW + 40
for y in (YA, YB):
    s.line(FX + FW + 6, y, KX, y, "ink2", 4)
s.line(KX, YA, KX, YB, "ink2", 4)
s.arrow(KX, YM, BX - 6, YM, **ARW)
s.rect(BX, BY, BW, BH, "panel", "ink2", r=18, sw=3)
s.text(BX + BW / 2, BY - 14, "haploclone", "h", "middle", "ink")
DOT_X, GRP_X, TREE_X = BX + 64, BX + 188, BX + 288
s.text(GRP_X, BY + 40, "分群", "b", "middle", "ink2")
s.text(TREE_X + 50, BY + 40, "排樹", "b", "middle", "ink2")
Y = YM - 4
OFF = [(0, 0), (10, -8), (-9, -7), (8, 9), (-8, 9), (1, -15)]
CEN = {"c1": (-26, -28), "c2": (26, -10), "c3": (-6, 34)}
for c, (cx, cy) in CEN.items():
    hexc = {"c1": "#2EA57F", "c2": "#8456C4", "c3": "#D8A31E"}[c]
    s.raw(f'<circle cx="{GRP_X + cx}" cy="{Y + cy}" r="22" style="fill:{hexc};opacity:.2"/>')
    for ox, oy in OFF:
        s.circle(DOT_X + cx + ox, Y + cy + oy, 5, "unphased", None)
        s.circle(GRP_X + cx + ox, Y + cy + oy, 5, c, None)
s.arrow(DOT_X + 54, Y, GRP_X - 56, Y, c="ink2", sw=3.5, head=11)
s.arrow(GRP_X + 56, Y, TREE_X - 22, Y, c="ink2", sw=3.5, head=11)
tree(TREE_X, Y, R=16, dx=50, dy=38)
# which feature feeds which step, as haploclone works (user comments 2026-12-19: HP under 分群, 「讀數配對放在排樹」)
PY = BY + BH - 34
for px, lab, hexc in ((GRP_X, "HP 分相", "#2C5F9E"), (TREE_X + 50, "讀數配對", GREEN)):
    w = lib.width(lab, lib.SIZES["b"]) + 26
    if px + w / 2 > BX + BW - 12:
        px = BX + BW - 12 - w / 2
    s.raw(f'<rect x="{px - w / 2}" y="{PY - 18}" width="{w}" height="36" rx="18" fill="#FFFFFF" stroke="{hexc}" stroke-width="3"/>')
    s.raw(f'<text x="{px}" y="{PY + 7}" text-anchor="middle" class="b" style="fill:{hexc}">{lab}</text>')
    s.arrow(px, PY - 22, px, Y + 70, c="ink2", sw=3.5, head=11)

# ---- 4. compare with the true tree ----
EQX = BX + BW + 34
equal(EQX, Y, True)
s.text(EQX, Y - 24, "？", "big", "middle", "ink2")
TBX, TBW = EQX + 28, 160
s.rect(TBX, Y - 74, TBW, 148, "on", "ink2", r=14, sw=2.5, dash=True)
tree(TBX + 28, Y, R=16, dx=50, dy=38)
TOPY, TRX = 60, TBX + TBW / 2
s.path(f"M{SC} {SY} L{SC} {TOPY} L{TRX} {TOPY}", c="ink2", sw=4)
s.arrow(TRX, TOPY, TRX, Y - 78, **ARW)
s.text((SC + TRX) / 2, TOPY - 14, "真值", "h", "middle", "ink")

TITLE = "驗證流程：加上 HP 分相和讀數配對"
NOTES = ("這頁接第 2 頁的流程，把 diplosim 換成加了兩個特徵的版本，不再畫沒加特徵的對照。"
         "diplosim 隨機產生 50 棵樹，每棵模擬兩種 long read 資料。"
         "第一種是 HP 分相，每條 read 知道來自 HP1 還是 HP2。"
         "第二種是讀數配對，一條 read 同時蓋到兩個 SNV，就有兩個都帶、只帶一個、都沒帶這幾種組合。"
         "兩種資料交給 haploclone，用在不同步驟：分群用 HP 分相，讓每個 SNV 的比例更準；排樹用讀數配對，看兩個突變有沒有一起出現，判斷是祖先和後代，還是兄弟。"
         "最後拿重建的樹和模擬的真值比，看形狀是不是一樣；問號表示不一定每棵都對。")

write_page("flow-features", page("flow-features", TITLE, s, notes=NOTES))
